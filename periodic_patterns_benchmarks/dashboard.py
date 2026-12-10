"""Streamlit front end for benchmark.py. Run from repository root.

python -m streamlit run periodic_patterns_benchmarks/dashboard.py
Optional: append -- --benchmark-dir path/to/benchmark
"""
from pathlib import Path
import argparse
import json
import sys
from urllib.parse import quote

# Streamlit executes this as a script; make both module and direct execution work.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import pandas as pd
import plotly.express as px
import plotly.graph_objects as go
import streamlit as st
from periodic_patterns_benchmarks.benchmark import (aggregate, BANDS, DIRECTIONS, KEY, STRATEGIES, CATEGORIES)

PAGES = ['Overview','All experiments','Coverage classification','Directional analysis',
         'Directional complementarity','Representation costs','Algorithm comparison',
         'Event contributions','Individual matrix explorer']
PERCENT_NAMES = ('coverage','frequency','contribution','fraction','relative_saving','mean_saving','min_saving','max_saving','weighted_coverage','mean_exactly_two','mean_all_three','mean_uncovered')
PERCENT_EXCEPTIONS = {'coverage_class','best_coverage_direction','coverage_holes_better','coverage_exact_better','coverage_equal','one_direction_sufficient','max_event_contribution_alpha'}


def pct_column(name):
    return name not in PERCENT_EXCEPTIONS and (any(x in name for x in PERCENT_NAMES) or name in ('exact_mean_coverage','holes_mean_coverage'))


def percent_view(df):
    out=df.copy()
    for c in out.columns:
        if pct_column(c) and pd.api.types.is_numeric_dtype(out[c]):
            out[c]=out[c]*100
            out=out.rename(columns={c:f'{c} (pp)' if 'difference' in c else f'{c} (%)'})
    return out


def pct(value):
    return f'{value:.2%}' if pd.notna(value) else 'Undefined'


def table(df, filename=None, key=None, height=None):
    st.dataframe(percent_view(df),hide_index=True,use_container_width=True, height=height or min(480, 38+35*max(1,len(df))))
    if filename:
        st.download_button('Download raw CSV (fractions)', df.to_csv(index=False).encode(), file_name=filename,
                           mime='text/csv',key=key or filename)


def chart(fig, key=None):
    fig.update_layout(legend_title_text='',margin=dict(l=20,r=20,t=40,b=20))
    st.plotly_chart(fig,use_container_width=True, key=key, config={'displaylogo':False,'toImageButtonOptions':{'format':'png','scale':2}})


def bar(df, x, y, title, *, fraction=False, color='method', key=None):
    d=df.copy()
    if fraction:
        d[y]=d[y]*100
    fig=px.bar(d,x=x,y=y,color=color if color in d else None,barmode='group',title=title,
               labels={y:y.replace('_',' ')+(' (%)' if fraction else ''),x:x.replace('_',' ')})
    if x=='coverage_class':
        fig.update_xaxes(categoryorder='array',categoryarray=[*BANDS,'undefined'])
    chart(fig,key)


@st.cache_data(show_spinner=False)
def load_snapshot(folder):
    folder=Path(folder)
    frames=[]
    for name in ('all_experiments','all_events','all_complementarity'):
        df=pd.read_csv(folder/f'{name}.csv', dtype={'matrix':str,'method':str})
        frames.append(df)
    return tuple(frames)


@st.cache_data(show_spinner=False)
def filtered_statistics(master, events, comp):
    return aggregate(master,events,comp)


def key_filter(df, master):
    return df.merge(master[KEY].drop_duplicates(),on=KEY,how='inner',validate='many_to_one')


def label(row):
    return f'{row.matrix} | b={row.block_size} | {row.method}'


def inspect_callback(key):
    st.session_state['inspect_key']=key
    st.session_state['page']='Individual matrix explorer'


def choose_inspect(frame, widget_key, method_column='method'):
    if frame.empty:
        return
    # Selection is independent of dataframe row ordering or UI sorting.
    candidates=frame.drop_duplicates(['matrix','block_size',method_column])
    options=[(r['matrix'],int(r['block_size']),r[method_column]) for _,r in candidates.iterrows()]
    chosen=st.selectbox('Open an individual experiment',options,format_func=lambda x:f'{x[0]} | b={x[1]} | {x[2]}',key=f'{widget_key}_pick')
    st.button('Inspect selected experiment',on_click=inspect_callback,args=(chosen,),key=f'{widget_key}_open')


def safe_csv(path):
    try:
        return pd.read_csv(path)
    except (OSError,ValueError,pd.errors.ParserError) as exc:
        st.warning(f'Cannot read {path.name}: {exc}')
        return pd.DataFrame()


def event_scatter(e, key, logarithmic=False):
    if e.empty:
        st.info('No events to display.'); return
    d=e.copy()
    d['frequency_pct']=100*d.frequency
    d['coverage_pct']=100*d.overall_coverage
    d['contribution_pct']=100*d.overall_contribution
    # Keep zero-contribution events visible. Marker area is proportional to contribution
    # above a small floor; no event IDs are assumed equivalent across matrices.
    d['marker_size']=d.contribution_pct.clip(lower=0.03)
    fig=px.scatter(d,x='frequency_pct',y='coverage_pct',size='marker_size',size_max=28,
                   color='method',hover_data={'matrix':True,'block_size':True,'alpha':True,'contribution_pct':':.4f','marker_size':False},
                   log_x=logarithmic,labels={'frequency_pct':'Relative event frequency (%)','coverage_pct':'Event coverage (%)','contribution_pct':'Matrix contribution (%)'},
                   title='Event frequency versus event coverage')
    fig.update_yaxes(range=[-2,102])
    chart(fig,key)
    st.caption('Each point is a local event. Marker area follows matrix contribution, with a small minimum size so zero-contribution events remain visible.')


def event_detail(e,key):
    if e.empty:
        st.info('No events in this partition.'); return
    e=e.sort_values(['overall_contribution','alpha'],ascending=[False,True]).copy()
    e['rank']=range(1,len(e)+1)
    e['cumulative_contribution']=e.overall_contribution.cumsum()
    event_scatter(e,f'{key}_scatter',st.checkbox('Logarithmic frequency axis',value=False,key=f'{key}_log'))
    limit=st.slider('Number of ranked events to display in bar chart',1,len(e),min(25,len(e)),key=f'{key}_limit') if len(e)>1 else 1
    ranked=e.head(limit).copy(); ranked['event']=ranked.alpha.astype(str)
    ranked['contribution_pct']=100*ranked.overall_contribution
    fig=px.bar(ranked,x='event',y='contribution_pct',title='Ranked event contributions',hover_data=['frequency','overall_coverage'],labels={'contribution_pct':'Contribution to matrix coverage (%)','event':'Event α'})
    fig.update_xaxes(type='category',categoryorder='array',categoryarray=ranked.event.tolist())
    chart(fig,f'{key}_rank')
    fig=go.Figure(go.Scatter(x=[0,*e['rank'].tolist()],y=[0,*(e.cumulative_contribution*100).tolist()],mode='lines+markers',name='Cumulative contribution'))
    fig.update_layout(title='Cumulative event contribution',xaxis_title='Number of events ranked by contribution',yaxis_title='Matrix coverage (%)')
    chart(fig,f'{key}_cumulative')
    table(e,f'{key}_events.csv',key=f'{key}_events_download')


def explorer(master, events):
    st.header('Individual matrix explorer')
    # Use all records in selected configuration, even if an earlier page was filtered.
    names=sorted(master.matrix.unique())
    requested=st.session_state.get('inspect_key')
    if requested and requested[0] in names:
        # Set before creating widgets, so cross-page navigation selects exact pair.
        st.session_state['explorer_matrix']=requested[0]
        st.session_state['explorer_b']=requested[1]
        st.session_state['explorer_method']=requested[2]
        del st.session_state['inspect_key']
    if st.session_state.get('explorer_matrix') not in names:
        st.session_state['explorer_matrix']=names[0]
    matrix=st.selectbox('Matrix',names,key='explorer_matrix')
    # Our current dataset belongs to the Harwell–Boeing (HB) collection.
    # The benchmark family (e.g. bcsstk) is not the SuiteSparse group.
    suitesparse_url = f'https://sparse.tamu.edu/HB/{quote(str(matrix), safe="")}'
    st.link_button(f'View {matrix} on SuiteSparse', suitesparse_url)
    subset=master[master.matrix==matrix]
    sizes=sorted(subset.block_size.unique())
    if st.session_state.get('explorer_b') not in sizes:
        st.session_state['explorer_b']=sizes[0]
    b=st.selectbox('Block size',sizes,key='explorer_b')
    subset=subset[subset.block_size==b]
    methods=sorted(subset.method.unique())
    if st.session_state.get('explorer_method') not in methods:
        st.session_state['explorer_method']=methods[0]
    method=st.radio('Algorithm',methods,horizontal=True,key='explorer_method')
    r=subset[subset.method==method].iloc[0]
    folder=Path(r.detail_path); run=folder.parent
    a,c,d=st.columns(3)
    a.metric('Overall coverage',pct(r.overall_coverage)); c.metric('Best direction',str(r.best_direction)); d.metric('Combined saving',pct(r.combined_relative_saving))
    st.caption(f'Source: {folder}')
    if not folder.is_dir():
        st.warning('Individual results path is unavailable. Rebuild benchmark after moving the result folders.'); return
    tabs=st.tabs(['Matrix properties','Coverage and costs','Events','Intervals','Periods','Complementarity','Algorithm comparison'])
    with tabs[0]:
        table(safe_csv(run/'matrix_properties.csv'),'matrix_properties.csv',key='detail_properties')
        try: st.json(json.loads((run/'configuration.json').read_text(encoding='utf-8')))
        except (OSError,ValueError) as exc: st.warning(str(exc))
    with tabs[1]:
        summary=pd.DataFrame([{'direction':s,'coverage':r[f'{s if s!="combined" else "overall"}_coverage'],
              'intervals':r[f'{s}_intervals'] if s!='combined' else r.total_intervals,'cost':r[f'{s}_cost'],
              'absolute_saving':r[f'{s}_absolute_saving'],'relative_saving':r[f'{s}_relative_saving']} for s in STRATEGIES])
        table(summary); st.caption('Combined cost keeps all independently selected rules; it is not optimized across directions.')
    with tabs[2]:
        e=events[(events.matrix==matrix)&(events.block_size==b)&(events.method==method)]
        event_detail(e,'detail_event')
        raw=safe_csv(folder/'events.csv')
        with st.expander('All individual event statistics'):
            table(raw,'events.csv',key='detail_event_raw')
        if not raw.empty:
            alpha=st.selectbox('Inspect event α',raw.alpha.tolist(),key='detail_alpha')
            try:
                event=json.loads((run/'event_details.json').read_text(encoding='utf-8'))[str(alpha)]
                st.json(event['bitmap']); coords=pd.DataFrame(event['G'],columns=['block_row','block_column'])
                st.write('Occurrence coordinates (first 1000 shown)'); table(coords.head(1000))
                st.download_button('Download all occurrence coordinates',coords.to_csv(index=False),file_name=f'event_{alpha}_coordinates.csv',key='detail_coords')
                index=json.loads((folder/'event_intervals.json').read_text(encoding='utf-8'))
                st.write(f'Selected interval IDs ({len(index[str(alpha)])}):',index[str(alpha)][:1000])
            except (OSError,ValueError,KeyError) as exc: st.warning(f'Event details unavailable: {exc}')
    with tabs[3]:
        intervals=safe_csv(folder/'intervals.csv')
        if not intervals.empty:
            chosen=st.multiselect('Filter interval events',sorted(intervals.alpha.unique()),key='interval_alpha')
            ds=st.multiselect('Filter interval directions',list(DIRECTIONS),default=list(DIRECTIONS),key='interval_dirs')
            periods=st.multiselect('Filter interval periods',sorted(intervals.p.unique()),key='interval_period')
            if chosen: intervals=intervals[intervals.alpha.isin(chosen)]
            intervals=intervals[intervals.direction.isin(ds)]
            if periods: intervals=intervals[intervals.p.isin(periods)]
        st.write(f'{len(intervals):,} intervals'); table(intervals,'intervals.csv',key='detail_intervals')
    with tabs[4]:
        periods=safe_csv(folder/'periods.csv')
        if 'alpha' not in periods and (folder/'period_events.csv').is_file():
            periods=periods.merge(safe_csv(folder/'period_events.csv'),on='p',how='left')
        if not periods.empty and 'p' in periods:
            selected=st.multiselect('Filter periods',sorted(periods.p.unique()),key='detail_periods_filter')
            if selected: periods=periods[periods.p.isin(selected)]
        st.caption('One row per (p, α). Period totals repeat across associated events; do not sum those repeated totals.')
        table(periods,'periods.csv',key='detail_periods')
    with tabs[5]:
        comp=safe_csv(folder/'complementarity.csv')
        if not comp.empty:
            comp['category']=comp.apply(lambda row: '+'.join(d for d in DIRECTIONS if row[d]) + ('_only' if 0<sum(row[d] for d in DIRECTIONS)<3 else '') if sum(row[d] for d in DIRECTIONS) else 'not_covered',axis=1)
            bar(comp,'category','fraction','Exclusive periodic coverage categories',fraction=True,key='detail_comp_bar')
        table(comp,'complementarity.csv',key='detail_comp')
    with tabs[6]:
        if (run/'comparison.csv').is_file():
            table(safe_csv(run/'comparison.csv'),'comparison.csv',key='detail_comparison')
            table(safe_csv(run/'comparison_events.csv'),'comparison_events.csv',key='detail_comparison_events')
        else: st.info('No same-run comparison file. The benchmark can still pair matching separate runs on its algorithm comparison page.')


def app():
    st.set_page_config(page_title='Sparse Matrix Periodicity Explorer',layout='wide',page_icon='📊')
    parser=argparse.ArgumentParser(add_help=False); parser.add_argument('--benchmark-dir',default='results/benchmark')
    args,_=parser.parse_known_args()
    root=Path(args.benchmark_dir).expanduser().resolve()
    st.title('Sparse Matrix Periodicity Explorer')
    try:
        manifest=json.loads((root/'manifest.json').read_text(encoding='utf-8'))
    except (OSError,ValueError) as exc:
        st.error(f'Benchmark not available: {exc}'); st.code('python -m periodic_patterns_benchmarks.benchmark'); return
    snapshot=root/manifest['snapshot']
    configurations={c['id']:c for c in manifest['configurations']}
    if not configurations:
        st.warning('No eligible experiments found. Check the audit and rebuild.')
        table(safe_csv(snapshot/'audit.csv')); return
    with st.sidebar:
        st.header('Experiment configuration')
        def config_label(cid):
            c=configurations[cid]['config']
            return f"rmin={c['r_min']} | cp={c['c_point']:g}, cr={c['c_rule']:g}, ch={c['c_hole']:g} | pmax={c['p_max']}"
        cid=st.selectbox('Cost and search settings',list(configurations),format_func=config_label)
        st.caption('Configurations are never pooled.')
        page=st.radio('Navigation',PAGES,key='page')
        st.caption(f'Snapshot: {snapshot.name}')
        if st.button('Reload benchmark data'):
            st.cache_data.clear(); st.rerun()
    master,events,comp=load_snapshot(str(snapshot/cid))
    if page=='Individual matrix explorer':
        explorer(master,events); return
    with st.sidebar:
        st.header('Filters')
        methods=st.multiselect('Algorithm',sorted(master.method.unique()),default=sorted(master.method.unique()))
        families=st.multiselect('Matrix family (filter only)',sorted(master.family.unique()),default=sorted(master.family.unique()))
        pool=master[master.family.isin(families)&master.method.isin(methods)]
        names=st.multiselect('Matrix (empty = all)',sorted(pool.matrix.unique()))
        sizes=st.multiselect('Block size (empty = all)',sorted(pool.block_size.unique()))
        if page!='Algorithm comparison':
            from periodic_patterns_benchmarks.benchmark import coverage_band
            selected_bands=st.multiselect('Overall coverage range', [*BANDS,'undefined'], default=[*BANDS,'undefined'])
            pool=pool[pool.overall_coverage.map(coverage_band).isin(selected_bands)]
    if names: pool=pool[pool.matrix.isin(names)]
    if sizes: pool=pool[pool.block_size.isin(sizes)]
    if pool.empty:
        st.info('No matching experiments. Adjust the sidebar filters.'); return
    e=key_filter(events,pool); c=key_filter(comp,pool)
    tables=filtered_statistics(pool,e,c)
    m=tables['all_experiments']; best=tables['matrix_summary']
    st.caption(f'{m.matrix.nunique()} distinct matrices · {len(m[KEY[:2]].drop_duplicates())} matrix–block size pairs · {len(m)} method results in current selection')
    if page=='Overview':
        a,b=st.columns(2); a.metric('Distinct matrices',m.matrix.nunique()); b.metric('Matrix–block size pairs',len(m[KEY[:2]].drop_duplicates()))
        for method,g in m.groupby('method'):
            a,b=st.columns(2); a.metric(f'{method.title()} mean overall coverage',pct(g.overall_coverage.mean()))
            direction=tables['direction_summary'].query('method == @method').iloc[0].best_by_mean
            b.metric(f'{method.title()} best direction by mean',direction or 'Undefined')
        bar(tables['coverage_classes'],'coverage_class','count','Matrix–block size pairs by overall coverage',key='overview_classes')
        table(tables['tested_pairs'],'tested_pairs.csv')
        with st.expander('Excluded / duplicate source runs (full snapshot)'):
            table(safe_csv(snapshot/'audit.csv'),'audit.csv')
    elif page=='All experiments':
        st.header('Master results table')
        ranges=st.multiselect('Coverage class',list(m.coverage_class.unique()),default=list(m.coverage_class.unique()))
        subset=m[m.coverage_class.isin(ranges)].sort_values('overall_coverage',ascending=False)
        table(subset.drop(columns=['partition_fingerprint','run_path']),'all_experiments.csv'); choose_inspect(subset,'master')
    elif page=='Coverage classification':
        st.header('Coverage classification')
        level=st.radio('Observation',['Matrix–block size pair','Best observed per matrix'],horizontal=True)
        pair=level.startswith('Matrix–block')
        classes=tables['coverage_classes' if pair else 'matrix_coverage_classes']; frame=m if pair else best
        bar(classes,'coverage_class','count','Coverage distribution',key='class_distribution')
        table(classes,'coverage_classes.csv' if pair else 'matrix_coverage_classes.csv')
        stats=tables['coverage_statistics']; table(stats[stats.level==('pair' if pair else 'matrix')])
        bands=st.multiselect('Select coverage classes',[*BANDS,'undefined'],default=list(BANDS))
        subset=frame[frame.coverage_class.isin(bands)].sort_values('overall_coverage',ascending=False)
        columns=['matrix','block_size','method','overall_coverage','coverage_class','detail_path']
        if not pair: columns.insert(2,'tied_best_block_sizes')
        table(subset[columns],'coverage_class_members.csv'); choose_inspect(subset,'classes')
        if not pair: st.caption('Best among tested sizes only. All tied best sizes are listed; the smallest is used for the detail link.')
    elif page=='Directional analysis':
        st.header('Directional analysis'); d=tables['direction_summary']
        bar(d,'direction','mean_coverage','Mean directional coverage (equal weight per pair)',fraction=True,key='direction_mean')
        bar(d,'direction','weighted_coverage','Weighted directional coverage (occupied blocks)',fraction=True,key='direction_weighted')
        bar(d,'direction','wins','Number of best-coverage occurrences',key='direction_wins'); table(d,'direction_summary.csv')
        st.caption('Tied directions all count as winners. Different criteria for the best direction may disagree.')
    elif page=='Directional complementarity':
        st.header('Directional complementarity')
        bar(tables['complementarity_categories'],'category','mean_fraction','Average exclusive coverage fractions',fraction=True,key='comp_categories')
        table(tables['complementarity_summary'],'complementarity_summary.csv'); table(tables['complementarity_categories'],'complementarity_categories.csv')
        ranking=tables['additional_coverage_ranking']; st.subheader('Additional coverage from combining directions')
        table(ranking,'additional_coverage_ranking.csv'); choose_inspect(ranking,'complementarity')
        with st.expander('Experiments for which one direction is sufficient'):
            table(ranking[ranking.additional_coverage.abs()<=1e-10])
    elif page=='Representation costs':
        st.header('Representation costs')
        st.info('Costs represent block positions only. Combined costs retain redundant directional rules and do not describe an optimized joint representation.')
        costs=tables['cost_summary']; bar(costs,'strategy','mean_saving','Mean relative savings',fraction=True,key='cost_mean')
        table(costs,'cost_summary.csv')
        strategy=st.radio('Rank experiments by saving',STRATEGIES,horizontal=True)
        ranking=tables['cost_ranking'].query('strategy == @strategy')
        table(ranking,'cost_ranking.csv'); choose_inspect(ranking,'cost')
    elif page=='Algorithm comparison':
        st.header('Exact versus holes')
        pairs=tables['algorithm_comparison']; summary=tables['algorithm_comparison_summary']
        st.caption('Paired comparisons require identical matrix, block size, configuration and support partition. Both methods must be selected in the sidebar.')
        if pairs.empty: st.info('No matching pairs in this selection.'); return
        scope=st.radio('Coverage scope',['overall',*DIRECTIONS],horizontal=True)
        d=pairs.copy(); d['exact_pct']=100*d[f'{scope}_coverage_exact']; d['holes_pct']=100*d[f'{scope}_coverage_holes']
        fig=px.scatter(d,x='exact_pct',y='holes_pct',hover_data=['matrix','block_size'],title='Exact versus holes coverage',labels={'exact_pct':'Exact coverage (%)','holes_pct':'Holes coverage (%)'})
        fig.add_shape(type='line',x0=0,y0=0,x1=100,y1=100,line=dict(dash='dash')); fig.update_xaxes(range=[-2,102]); fig.update_yaxes(range=[-2,102],scaleanchor='x',scaleratio=1)
        chart(fig,'comparison_scatter'); table(summary,'algorithm_comparison_summary.csv')
        st.caption('Positive coverage/saving difference favors holes; positive cost difference means holes is more expensive. Combined cost differences are descriptive only.')
        s=scope if scope!='overall' else 'combined'
        columns=['matrix','block_size',f'{scope}_coverage_exact',f'{scope}_coverage_holes',f'{scope}_coverage_difference',f'{s}_cost_exact',f'{s}_cost_holes',f'{s}_cost_difference',f'{s}_relative_saving_difference']
        order=st.radio('Ranking',['Largest coverage improvement','Smallest coverage improvement','Largest saving improvement','Smallest saving improvement'],horizontal=True)
        field=f'{s}_relative_saving_difference' if 'saving' in order else f'{scope}_coverage_difference'
        ranked=pairs.sort_values(field,ascending=order.startswith('Smallest'))
        table(ranked[columns],'algorithm_comparison_selected.csv'); st.download_button('Download all paired statistics',pairs.to_csv(index=False),file_name='algorithm_comparison.csv')
        choose_inspect(ranked.assign(method=st.radio('Inspect method',['exact','holes'],horizontal=True)), 'comparison')
    elif page=='Event contributions':
        st.header('Event contributions')
        st.markdown(r'$\gamma_\alpha=f_\alpha\rho_\alpha$ — contribution to overall matrix coverage.')
        mode=st.radio('View',['All events in selection','Individual experiment'],horizontal=True)
        if mode=='All events in selection':
            st.caption('Pooled points weight experiments with more distinct supports more heavily. Algorithms are shown separately below; event identifiers are local.')
            logarithmic=st.checkbox('Logarithmic frequency axis',value=False,key='pooled_log')
            for method in sorted(e.method.unique()):
                st.subheader(method.title()); event_scatter(e[e.method==method],f'pooled_{method}',logarithmic)
            table(tables['event_contribution_summary'],'event_contribution_summary.csv'); choose_inspect(m,'events')
            st.download_button('Download consolidated event results',tables['all_events'].to_csv(index=False),file_name='all_events.csv')
            st.download_button('Download cumulative contributions',tables['cumulative_event_contributions'].to_csv(index=False),file_name='cumulative_event_contributions.csv')
        else:
            choices=[tuple(r) for r in m[KEY].itertuples(index=False,name=None)]
            choice=st.selectbox('Experiment',choices,format_func=lambda x:f'{x[0]} | b={x[1]} | {x[2]}')
            selected=e[(e.matrix==choice[0])&(e.block_size==choice[1])&(e.method==choice[2])]
            event_detail(selected,'events_individual')
            st.button('Open detailed individual results',on_click=inspect_callback,args=(choice,))

if __name__=='__main__':
    app()
