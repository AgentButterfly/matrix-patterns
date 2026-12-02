#!/usr/bin/env python3
"""Verify Octave/MATLAB coverage exports and build the CSVs and workbook."""
import argparse
from collections import Counter
from functools import lru_cache
import csv
from math import isclose
from pathlib import Path

import numpy as np
from scipy.io import loadmat, mmread
from openpyxl import Workbook, load_workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Alignment, Font, PatternFill
from openpyxl.utils import get_column_letter

REPO = Path(__file__).resolve().parents[1]
NUMERIC_KEYS = {"block_size", "point_cost", "rule_cost", "hole_cost", "max_period"}
identity = ('batch','matrix','block_size','event_type','direction','method','point_cost','rule_cost','hole_cost','max_period')
job_id = ('batch','matrix','block_size','point_cost','rule_cost','hole_cost','max_period')
directions = ('row','column','diagonal')
methods = ('holes','exact_intervals')
event_types = ('support','exact')

def rows(path):
    with path.open(newline='') as f:
        yield from csv.DictReader(f)

def pick(row, fields):
    return tuple(float(row[f]) if f in NUMERIC_KEYS else row[f] for f in fields)

def key(row):
    return pick(row, identity)

def order(row):
    return (row['matrix'],int(row['block_size']), -float(row['rule_cost']),row['event_type'],
            directions.index(row['direction']),methods.index(row['method']))

def read_reports(raw_dir):
    tables = {"summary": [], "rules": []}
    headers = {}
    files = sorted(raw_dir.glob("*_summary.csv"))
    if not files:
        raise ValueError(f"No raw summary CSVs found in {raw_dir}")
    for path in files:
        prefix = path.name.removesuffix("_summary.csv")
        for table, records in tables.items():
            with (raw_dir / f"{prefix}_{table}.csv").open(newline="") as stream:
                reader = csv.DictReader(stream)
                assert headers.setdefault(table, reader.fieldnames) == reader.fieldnames, prefix
                records.extend(reader)
    return tables, headers


def compare_previous(summaries):
    batches = [
        ('historical',REPO/'results/periodic_supports_comparison.csv'),
        ('bcs_selected',REPO/'results/bcs_periodic_grouping_comparison.csv'),
    ]
    total=0
    for batch,file in batches:
        for record in rows(file):
            for method,old in [('holes','holes'),('exact_intervals','exact')]:
                group=record.get('grouping','support')
                row_key = key(record | {'batch': batch, 'event_type': group, 'method': method})
                report = summaries[row_key]
                fields={'occupied_blocks':'occupied_blocks','event_types_present':'groups' if 'groups' in record else 'support_groups',
                        'selected_rules':f'{old}_rules','covered_blocks':f'{old}_covered','residual_blocks':f'{old}_residual',
                        'representation_cost':f'{old}_cost','max_selected_period':f'{old}_max_selected_period'}
                for column,source in fields.items():
                    assert float(report[column]) == float(record[source]), (row_key,column,report[column],record[source])
                assert int(report['hole_slots']) == (int(record['holes_exceptions']) if old=='holes' else 0), row_key
                total += 1
    print(f'{total} detailed scan totals match the published comparisons.',flush=True)

@lru_cache(maxsize=1)
def matrix(name, stiffness_data):
    for folder in [REPO / 'data/raw/HB', stiffness_data]:
        if folder is None:
            continue
        path=folder/f'{name}.mtx'
        if path.is_file():
            A=mmread(path).tocsr()
            break
    else:
        A=loadmat(REPO/'data/raw/HB'/f'{name}.mat',simplify_cells=True)['Problem']['A'].tocsr()
    A.sum_duplicates()
    A.eliminate_zeros()
    return A.tocoo()

@lru_cache(maxsize=1)
def grid_for(name, b, stiffness_data):
    A = matrix(name, stiffness_data)
    h,w=(x+b-1 for x in A.shape)
    h//=b
    w//=b
    bi,bj=A.row//b,A.col//b
    raw_keys=bi.astype(np.int64)*w+bj
    perm=np.lexsort((A.col,A.row,raw_keys))
    sorted_keys=raw_keys[perm]
    boundaries=np.r_[0,np.flatnonzero(np.diff(sorted_keys))+1,len(sorted_keys)]
    occupied={}
    ids=[{},{}]
    occupancy=[Counter() for _ in directions]
    type_counts=[[Counter() for _ in directions] for _ in event_types]
    for first,last in zip(boundaries,boundaries[1:]):
        if first == last:
            continue
        i,j=divmod(int(sorted_keys[first]),w)
        sub=perm[first:last]
        height,width=min(b,A.shape[0]-i*b),min(b,A.shape[1]-j*b)
        pos=(A.row[sub]%b*width+A.col[sub]%b).astype(np.int64)
        support=(height,width,pos.tobytes())
        support_id=ids[0].setdefault(support,len(ids[0]))
        exact=(support_id,A.data[sub].tobytes())
        exact_id=ids[1].setdefault(exact,len(ids[1]))
        coord=(i+1,j+1)
        occupied[coord]=(support_id,exact_id)
        for scan,line in enumerate((i+1,j+1,j-i)):
            occupancy[scan][line]+=1
            type_counts[0][scan][line,support_id]+=1
            type_counts[1][scan][line,exact_id]+=1
    return h,w,occupied,occupancy,type_counts, [len(m) for m in ids]

def coordinates(ts,direction,line):
    if direction=='row':
        return [(line,t) for t in ts]
    if direction=='column':
        return [(t,line) for t in ts]
    return [(t,t+line) for t in ts]

def block_list(s):
    return [tuple(map(int,p.split(':'))) for p in s.split()]

def validate_and_roll_up(summaries, rules, stiffness_data):
    checked={}
    covered_by_line={}
    period_stats={}
    group_map={}
    for rule in rules:
        k=key(rule)
        report=summaries[k]
        direction=rule['direction']
        g=event_types.index(rule['event_type'])
        d=directions.index(direction)
        line,group,index,period,first,last,slots,actual,new,overlap,hole_n,group_on_line,occupied_in_line,line_slots,total=(
            int(rule[f]) for f in ('line','group_id','rule_index','period','first_t','last_t','span_slots',
                                  'actual_occurrences','newly_covered','overlap_occurrences','hole_slots',
                                  'event_occurrences_on_line','occupied_blocks_on_line','grid_slots_on_line','occupied_blocks_in_direction'))
        ts=list(map(int,rule['matched_t'].split()))
        holes=list(map(int,rule['hole_t'].split()))
        matched=block_list(rule['matched_blocks'])
        exceptions=block_list(rule['hole_blocks'])
        assert ts == sorted(set(ts)) and holes == sorted(set(holes)), k
        assert first==ts[0] and last==ts[-1] and period>0, k
        assert actual==len(ts)==len(matched) and hole_n==len(holes)==len(exceptions), k
        assert not set(ts)&set(holes) and sorted(ts+holes)==list(range(first,last+1,period)),k
        assert actual+hole_n==slots and actual==new+overlap and new>0,k
        assert matched==coordinates(ts,direction,line) and exceptions==coordinates(holes,direction,line),k
        assert hole_n==0 or rule['method']=='holes',k
        assert 0<period<=float(report['max_period']),k
        h,w,occ,live,line_counts,type_counts=grid_for(rule['matrix'], int(rule['block_size']), stiffness_data)
        expected_slots=w if d==0 else h if d==1 else min(h,w-line)-max(1,1-line)+1
        assert expected_slots==line_slots and live[d][line]==occupied_in_line and total==len(occ),k
        sig=occ[matched[0]][g]
        assert all(occ[block][g]==sig for block in matched),k
        assert all(occ.get(block,(-1,-1))[g]!=sig for block in exceptions),k
        assert all(1<=i<=h and 1<=j<=w for i,j in matched+exceptions),k
        assert line_counts[g][d][line,sig]==group_on_line,k
        type_key=(rule['matrix'],rule['block_size'],rule['event_type'], group)
        assert group_map.setdefault(type_key,sig)==sig,k
        line_key=k+(line,group)
        past,last_index=covered_by_line.get(line_key,(set(),0))
        assert index==last_index+1 and len(set(matched)-past)==new,k
        past.update(matched)
        covered_by_line[line_key]=(past,index)
        counter,types,periods,lines=checked.setdefault(k,(Counter(),set(),set(),set()))
        counter.update({'rules':1,'new':new,'holes':hole_n})
        types.add(group)
        periods.add(period)
        lines.add(line)
        s=period_stats.setdefault(k+(period,),{'rules':0,'actual':0,'new':0,'holes':0,'types':set(),'matched':set()})
        s['rules'] += 1
        s['actual'] += actual
        s['new'] += new
        s['holes'] += hole_n
        s['types'].add(group)
        s['matched'].update(matched)
    # This second pass also verifies totals for scans with zero selected rules.
    for k,row in summaries.items():
        h,w,occ,_,_,type_counts=grid_for(row['matrix'], int(row['block_size']), stiffness_data)
        assert int(row['occupied_blocks'])==len(occ) and int(row['grid_blocks'])==h*w,k
        assert int(row['event_types_present'])==type_counts[event_types.index(row['event_type'])],k
        count,types,periods,lines=checked.get(k,(Counter(),set(),set(),set()))
        covered=count['new']; residual=len(occ)-covered
        assert (covered,residual,len(types),count['rules'],len(periods),len(lines),count['holes'],max(periods,default=0))==tuple(
            int(row[f]) for f in ('covered_blocks','residual_blocks','event_types_detected','selected_rules','distinct_periods','lines_with_rules','hole_slots','max_selected_period')),k
        cost=residual*float(row['point_cost'])+count['rules']*float(row['rule_cost'])+count['holes']*float(row['hole_cost'])
        assert isclose(float(row['representation_cost']), cost, rel_tol=1e-12, abs_tol=1e-12), k
        expected_percent = 100 * covered / len(occ) if occ else 0
        assert isclose(float(row['coverage_percent']), expected_percent, abs_tol=1e-8), k
    periods=[]
    for compound,s in period_stats.items():
        k,p=compound[:-1],compound[-1]
        total=int(summaries[k]['occupied_blocks'])
        unique=len(s['matched'])
        periods.append({column: summaries[k][column] for column in identity} | {
            'period':p,'detected_event_types':len(s['types']),'selected_rules':s['rules'],
            'actual_matches_with_overlap':s['actual'],'unique_matched_blocks':unique,
            'newly_covered_by_this_period':s['new'],'hole_slots':s['holes'],'occupied_blocks_in_direction':total,
            'unique_match_percent':round(100*unique/total,8)})
    return sorted(periods,key=lambda r:order(r)+(r['period'],))

def save_csv(path, headers, records):
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f, fieldnames=headers, lineterminator='\n')
        writer.writeheader()
        writer.writerows(records)

def write_sheet(book, name, headers, records):
    sheet=book.create_sheet(name)
    keys=['matrix','block_size','direction','event_type','method','rule_cost']
    front={
        'By direction':['covered_blocks','occupied_blocks','coverage_percent','event_types_detected','selected_rules','distinct_periods','lines_with_rules'],
        'By period':['period','unique_matched_blocks','occupied_blocks_in_direction','unique_match_percent','detected_event_types','selected_rules'],
        'Selected rules':['line','group_id','period','actual_occurrences','occupied_blocks_on_line','occupied_blocks_in_direction','matched_blocks','hole_slots','hole_blocks'],
    }
    priority=keys+front[name]
    headers=priority+[field for field in headers if field not in priority]
    sheet.freeze_panes='C2'
    sheet.auto_filter.ref=f'A1:{get_column_letter(len(headers))}{len(records)+1}'
    for i,header in enumerate(headers,1):
        dim=sheet.column_dimensions[get_column_letter(i)]
        dim.width=max(12, min(len(header)+3, 32))
        if header in ('matched_blocks','hole_blocks','matched_t','hole_t'):
            dim.width=38
    fill=PatternFill('solid', fgColor='1F4E78')
    font=Font(color='FFFFFF',bold=True)
    titles=[]
    for header in headers:
        cell=WriteOnlyCell(sheet,value=header.replace('_',' '))
        cell.fill = fill
        cell.font = font
        cell.alignment=Alignment(wrap_text=True,vertical='center')
        titles.append(cell)
    sheet.row_dimensions[1].height=30
    sheet.append(titles)
    text_fields={'batch','matrix','event_type','direction','method','matched_t','hole_t','matched_blocks','hole_blocks'}
    for record in records:
        values=[]
        for header in headers:
            value=record[header]
            if header=='event_type':
                values.append({'support':'Same support','exact':'Block equality'}[value])
            elif header=='method':
                values.append({'holes':'With holes','exact_intervals':'Exact intervals'}[value])
            elif header in text_fields:
                assert len(str(value))<=32767, (name,header,len(value))
                values.append(value or None)
            elif str(value)=='Inf':
                values.append('unbounded')
            elif header.endswith('_percent'):
                cell=WriteOnlyCell(sheet,value=float(value)/100)
                cell.number_format='0.00%'
                values.append(cell)
            else:
                number=float(value)
                values.append(int(number) if number.is_integer() else number)
        sheet.append(values)

def write_workbook(path, tables, jobs):
    book=Workbook(write_only=True)
    info=book.create_sheet('Read me')
    info.column_dimensions['A'].width=25
    info.column_dimensions['B'].width=125
    (summary, periods, rules) = [records for _, _, records in tables]
    for title,note in [
        ('Periodic block coverage','Filter By direction for a matrix, block size, event type and scan. Use By period and Selected rules to drill down.'),
        ('Scope',f'{len({(r["matrix"],r["block_size"]) for r in jobs})} matrix–block-size pairs, {len(jobs)} settings, {len(summary)} direction rows, {len(periods)} period rows and {len(rules)} selected rules.'),
        ('historical','Earlier unbounded comparison, plus exact block grouping rerun on those settings.'),
        ('bcs_selected','The 28 BCS pairs previously mined with both groupings and both rule costs.'),
        ('bcs_screened','The 48 remaining BCS pairs from the initial size screen, mined here with the same settings.'),
        ('Event type','support groups match block shape and nonzero positions. exact groups also match coefficient values.'),
        ('Method','holes allows missing occurrences. exact_intervals requires every step within a selected interval to contain the event type.'),
        ('Event types detected','Distinct event groups with at least one selected rule. Selected rules counts periodic runs.'),
        ('Denominators','Occupied blocks are nonempty blocks across the direction. Grid blocks include empty positions. Each rule also gives the occupied count and capacity of its scan line.'),
        ('Coordinates','Block indices are 1-based. Row scans fix i, column scans fix j, and diagonal scans fix the signed offset j−i. matched blocks lists i:j for each actual occurrence.'),
        ('Actual vs span','Span slots counts theoretical period steps including holes. Actual occurrences counts observed matches.'),
        ('Overlap','Newly covered counts each block once in the selection order. A block can match multiple periods or be covered in different scan directions.'),
        ('Period totals','Unique matched blocks de-duplicates overlaps within one period. The same block can still match another period.'),
        ('Zero results','By direction includes zero-coverage cases. By period and Selected rules contain the runs the greedy algorithms selected.'),
    ]:
        info.append([title,note])
    for name, headers, records in tables:
        write_sheet(book, name, headers, records)
    book.save(path)
    check = load_workbook(path, read_only=True, data_only=True)
    for name, _, records in tables:
        logical_rows = sum(1 for _ in check[name].values) - 1
        assert logical_rows == len(records), (name, logical_rows)
    check.close()

PERIOD_COLUMNS = identity + (
    "period", "detected_event_types", "selected_rules", "actual_matches_with_overlap",
    "unique_matched_blocks", "newly_covered_by_this_period", "hole_slots",
    "occupied_blocks_in_direction", "unique_match_percent",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("plan", type=Path, help="full run plan CSV, before or after splitting")
    parser.add_argument("raw_dir", type=Path, help="directory with pairs of *_summary.csv and *_rules.csv")
    parser.add_argument("output_dir", type=Path, help="directory for the report CSVs and workbook")
    parser.add_argument("--stiffness-data", type=Path, help="directory with the three additional MTX files")
    parser.add_argument("--check-benchmarks", action="store_true", help="compare against both full benchmark CSVs")
    args = parser.parse_args()
    tables, headers = read_reports(args.raw_dir)
    summary, rules = tables["summary"], tables["rules"]
    jobs = list(rows(args.plan))
    summary.sort(key=order)
    rules.sort(key=lambda r: order(r) + (int(r["group_id"]), int(r["line"]), int(r["rule_index"])))
    summaries = {key(r): r for r in summary}
    expected = {
        pick(job, job_id) + (group, direction, method)
        for job in jobs
        for group in event_types
        for direction in directions
        for method in methods
    }
    observed = {
        pick(row, job_id) + (row["event_type"], row["direction"], row["method"])
        for row in summary
    }
    if expected != observed or len(summary) != len(expected):
        raise ValueError(f"Raw exports do not match the plan: {len(expected-observed)} missing, "
                         f"{len(observed-expected)} extra, {len(summary)-len(observed)} duplicate scans")
    if args.check_benchmarks:
        compare_previous(summaries)
    periods = validate_and_roll_up(summaries, rules, args.stiffness_data)
    print(f"Verified {len(summary)} direction rows, {len(periods)} period rows "
          f"and {len(rules)} selected rules.", flush=True)

    args.output_dir.mkdir(parents=True, exist_ok=True)
    for name, columns, records in [
        ("direction_summary.csv", headers["summary"], summary),
        ("period_summary.csv", PERIOD_COLUMNS, periods),
        ("selected_rules.csv", headers["rules"], rules),
    ]:
        save_csv(args.output_dir / name, columns, records)
    write_workbook(args.output_dir / "periodic_coverage.xlsx", (
        ("By direction", headers["summary"], summary),
        ("By period", PERIOD_COLUMNS, periods),
        ("Selected rules", headers["rules"], rules),
    ), jobs)
    print(f"Workbook and CSV files written to {args.output_dir}.")


if __name__ == "__main__":
    main()
