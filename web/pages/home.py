import dash
from dash import Input, Output, callback, html

from web.pipelines import PIPELINES

dash.register_page(__name__, path="/", name="Overview")

layout = html.Div([html.H1("Overview"), html.Div(id="home-body")])


@callback(Output("home-body", "children"), Input("pipeline-select", "value"))
def show_pipeline(key):
    p = PIPELINES[key]
    return [
        html.H2(f"{p['label']} v{p['version']}"),
        html.P("Start a run on the New run page. When it finishes, its tables and plots "
               "appear on the Results page, and its files on the Files page."),
        html.H3("What the results page answers"),
        html.Ul([html.Li(s["question"]) for s in p["results"]]),
    ]
