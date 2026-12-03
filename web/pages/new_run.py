"""Dynamic New run form (SCRUM3-37)."""
import base64
import json

import dash
from dash import ALL, Input, Output, State, callback, dcc, html

from web import db
from web.pipelines import PIPELINES, check_samplesheet
from web.storage import get_storage

dash.register_page(__name__, path="/new-run", name="New run")

layout = html.Div([
    html.H1("New run"),
    html.Div(id="run-form"),
    html.Button("Start run", id="run-submit", className="primary"),
    html.Div(id="run-message", role="status"),
])


def _field(f):
    label = html.Label(f["label"] + (" *" if f.get("required") else ""))
    fid = {"type": "run-field", "field": f["id"]}
    if f["type"] == "upload":
        control = dcc.Upload(id={"type": "run-upload", "field": f["id"]},
                             children=html.Div("Drop a CSV here or click to choose one"),
                             className="upload", multiple=False)
    elif f["type"] == "dropdown":
        control = dcc.Dropdown(id=fid, options=f["options"], value=f.get("default"), clearable=False)
    else:
        control = dcc.Input(id=fid, type="number" if f["type"] == "number" else "text",
                            value=f.get("default"), debounce=True)
    help_text = html.Small(f["help"], className="help") if f.get("help") else None
    return html.Div([label, control, help_text], className="field")


@callback(Output("run-form", "children"), Output("run-message", "children", allow_duplicate=True),
          Input("pipeline-select", "value"), prevent_initial_call="initial_duplicate")
def build_form(key):
    return [_field(f) for f in PIPELINES[key]["fields"]], ""


@callback(Output({"type": "run-upload", "field": ALL}, "children"),
          Input({"type": "run-upload", "field": ALL}, "filename"), prevent_initial_call=True)
def show_filename(names):
    return [html.Div(n or "Drop a CSV here or click to choose one") for n in names]


@callback(Output("run-message", "children"),
          Input("run-submit", "n_clicks"),
          State("pipeline-select", "value"),
          State({"type": "run-field", "field": ALL}, "value"),
          State({"type": "run-field", "field": ALL}, "id"),
          State({"type": "run-upload", "field": ALL}, "contents"),
          State({"type": "run-upload", "field": ALL}, "filename"),
          State({"type": "run-upload", "field": ALL}, "id"),
          prevent_initial_call=True)
def submit(_, key, values, ids, contents, filenames, upload_ids):
    params = {i["field"]: v for i, v in zip(ids, values)}
    uploads = {i["field"]: (c, n) for i, c, n in zip(upload_ids, contents, filenames)}

    problems = [f"{f['label']} is required." for f in PIPELINES[key]["fields"]
                if f.get("required") and f["type"] != "upload" and params.get(f["id"]) in (None, "")]
    problems += [f"Choose a file for {f['label']}." for f in PIPELINES[key]["fields"]
                 if f.get("required") and f["type"] == "upload" and not uploads.get(f["id"], (None,))[0]]

    sheet_bytes = None
    if "samplesheet" in uploads and uploads["samplesheet"][0]:
        sheet_bytes = base64.b64decode(uploads["samplesheet"][0].split(",", 1)[1])
        problems += check_samplesheet(key, sheet_bytes)

    if problems:
        return html.Div([html.P("The run was not started. Fix these and try again:"),
                         html.Ul([html.Li(p) for p in problems])], className="error")

    con = db.connect()
    run_id = db.create_run(con, key, params.get("run_name", ""), params)
    if sheet_bytes is not None:
        key_name = get_storage().upload(f"runs/{run_id}/samplesheet.csv", sheet_bytes)
        params["samplesheet"] = key_name
        con.execute("UPDATE runs SET params = ? WHERE run_id = ?",
                    (json.dumps(params), run_id))
        con.commit()
    # Launching the job on AWS Batch belongs to SCRUM3-27/31; the record is ready for it.
    return html.Div([html.P(f"Run {run_id} started: {params.get('run_name')}."),
                     dcc.Link("Open its results page", href=f"/results?run={run_id}")],
                    className="ok")
