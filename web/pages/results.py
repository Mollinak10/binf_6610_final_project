"""Reusable results page (SCRUM3-38). Sections come from the pipeline registry."""
import base64
from pathlib import Path

import dash
import plotly.express as px
from dash import Input, Output, State, callback, dash_table, dcc, html

from web import db
from web import results_data as rd
from web.pipelines import GR_INDUCED_GENES, NEGATIVE_CONTROL_GENES, PIPELINES

dash.register_page(__name__, path="/results", name="Results")

COLORS = {"dex_0min": "#8B95A1", "dex_15min": "#2F4FBF"}
STATUS_COLORS = {"gained": "#2F4FBF", "lost": "#C2410C", "unchanged": "#B8C0CA", "no_padj": "#E3E7EC"}


def layout(run=None, **_):
    return html.Div([
        html.H1("Results"),
        html.Div(className="row", children=[
            html.Div([html.Label("Run"), dcc.Dropdown(id="results-run", value=int(run) if run else None,
                                                      placeholder="Choose a run")], className="grow"),
            html.Div([html.Label("Results folder"),
                      dcc.Input(id="results-dir", type="text", debounce=True,
                                placeholder="e.g. /scratch/kaul.mo/shared_smoke")], className="grow"),
            html.Button("Show results", id="results-show", className="primary"),
        ]),
        html.Div(id="results-body"),
    ])


@callback(Output("results-run", "options"), Input("pipeline-select", "value"))
def run_options(key):
    return [{"label": f"{r['run_id']}: {r['run_name']} ({r['created_at'][:10]})", "value": r["run_id"]}
            for r in db.list_runs(db.connect(), key)]


@callback(Output("results-dir", "value"), Input("results-run", "value"), prevent_initial_call=False)
def fill_dir(run_id):
    run = db.get_run(db.connect(), run_id) if run_id else None
    return (run or {}).get("outdir") or dash.no_update


@callback(Output("results-body", "children"), Input("results-show", "n_clicks"),
          State("results-run", "value"), State("results-dir", "value"), State("pipeline-select", "value"))
def render(_, run_id, folder, key):
    con = db.connect()
    run = db.get_run(con, run_id) if run_id else None
    if run:
        key = run["pipeline"]
        if folder and folder != run.get("outdir"):
            db.set_outdir(con, run_id, folder)
    if not folder:
        return html.P("Choose a run and enter the folder its outputs were written to.", className="empty")
    if not Path(folder).is_dir():
        return html.P(f"Folder not found on this machine: {folder}", className="error")
    return [_section(s, folder) for s in PIPELINES[key]["results"]]


def _section(spec, root):
    files = {pat: rd.find_file(root, pat) for pat in spec["files"]}
    head = [html.H2(spec["title"]), html.P(spec["question"], className="question")]
    if spec["kind"] != "files" and not all(files.values()):
        missing = ", ".join(p for p, f in files.items() if f is None)
        return html.Section(head + [html.P(f"Not in this run yet: {missing}", className="empty")])
    try:
        body = BUILDERS[spec["kind"]](files, root)
    except Exception as exc:  # show a readable error instead of a blank page
        body = [html.P(f"Could not read this section: {exc}", className="error")]
    return html.Section(head + body)


def _table(df, page_size=12):
    return dash_table.DataTable(df.to_dict("records"), [{"name": c, "id": c} for c in df.columns],
                                page_size=page_size, sort_action="native", style_table={"overflowX": "auto"},
                                style_cell={"fontFamily": "inherit", "fontSize": 13, "padding": "4px 8px"})


def _fig(fig):
    fig.update_layout(template="simple_white", margin=dict(l=40, r=20, t=30, b=40), height=360)
    return dcc.Graph(figure=fig, config={"displaylogo": False})


def qc(files, _):
    df = rd.read_table(files["alignment_stats.tsv"])
    long = df.melt(id_vars=["sample_id"], value_vars=[c for c in
                   ["input_reads", "aligned_reads", "duplicate_reads", "kept_reads"] if c in df.columns],
                   var_name="stage", value_name="reads")
    return [_fig(px.bar(long, x="sample_id", y="reads", color="stage", barmode="group")), _table(df)]


def peaks(files, _):
    df = rd.read_table(files["peak_counts.tsv"])
    return [_fig(px.bar(df, x="sample_id", y="peak_count", color="condition", color_discrete_map=COLORS)),
            _table(df)]


def volcano(files, _):
    import numpy as np
    df = rd.read_table(files["de_results*.tsv"])
    df["-log10 padj"] = -np.log10(df["padj"].clip(lower=1e-300))
    fig = px.scatter(df.dropna(subset=["padj"]), x="log2FoldChange", y="-log10 padj", color="status",
                     color_discrete_map=STATUS_COLORS, hover_data=["peak_id", "chrom", "start", "end"])
    for x in (np.log2(1.5), -np.log2(1.5)):
        fig.add_vline(x=x, line_dash="dot", line_color="#8B95A1")
    fig.add_hline(y=-np.log10(0.05), line_dash="dot", line_color="#8B95A1")
    top = df[df["status"] == "gained"].sort_values("log2FoldChange", ascending=False).head(20)
    return [_table(rd.status_counts(df)), _fig(fig), html.H3("Strongest gains"), _table(top, 10)]


def pca(files, _):
    df = rd.read_table(files["ip_scaling_pca.tsv"])
    var = rd.read_table(files["pca_variance.tsv"]).set_index("component")["percent_variance"]
    fig = px.scatter(df, x="PC1", y="PC2", color="condition", text="sample_id", color_discrete_map=COLORS)
    fig.update_traces(textposition="top center", marker_size=12)
    fig.update_layout(xaxis_title=f"PC1 ({var.get('PC1', 0):.0f}%)", yaxis_title=f"PC2 ({var.get('PC2', 0):.0f}%)")
    return [_fig(fig), _table(df)]


def image(files, _):
    path = next(iter(files.values()))
    data = base64.b64encode(Path(path).read_bytes()).decode()
    return [html.Img(src=f"data:image/png;base64,{data}", className="plot-img", alt="Average signal")]


def genes(files, _):
    df = rd.read_table(files["de_results_annotated.tsv"])
    table = rd.genes_near_gained(df, GR_INDUCED_GENES + NEGATIVE_CONTROL_GENES)
    if table is None:
        return [html.P("de_results_annotated.tsv has no nearest-gene and distance columns the page recognises.", className="empty")]
    note = html.P("GAPDH is the negative control. In the smoke set FKBP5 has no gene line, "
                  "so it shows no gained site there.", className="help")
    return [_table(table), note]


def motifs(files, _):
    return [_table(rd.top_motifs(rd.read_table(files["sea.tsv"])), 10),
            html.P("Ranked by SEA's log E-value; close ranks can swap between runs.", className="help")]


def file_list(files, root):
    found = rd.find_files(root, list(files))
    if not found:
        return [html.P("No output files found in this folder.", className="empty")]
    return [html.P("Downloads work once the folder is attached to a run.", className="help"),
            html.Ul([html.Li(html.A(p.name, href=f"/download?path={p}", target="_blank")) for p in found])]


BUILDERS = {"qc": qc, "peaks": peaks, "volcano": volcano, "pca": pca, "image": image,
            "genes": genes, "motifs": motifs, "files": file_list}
