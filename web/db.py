"""Run records in SQLite.

Placeholder tables until the team's schema (SCRUM3-32/33) is merged; swap the
SQL here for Fardina's tables and the pages keep working.
"""
import json
import os
import sqlite3
from datetime import datetime, timezone

from web.pipelines import PIPELINES

SCHEMA = """
CREATE TABLE IF NOT EXISTS pipelines (
    name TEXT PRIMARY KEY, label TEXT NOT NULL, version TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS runs (
    run_id INTEGER PRIMARY KEY AUTOINCREMENT,
    pipeline TEXT NOT NULL REFERENCES pipelines(name),
    run_name TEXT NOT NULL,
    params TEXT NOT NULL,
    status TEXT NOT NULL DEFAULT 'submitted',
    outdir TEXT,
    created_at TEXT NOT NULL);
"""


def connect(path=None):
    con = sqlite3.connect(path or os.environ.get("WEB_DB", "web_platform.sqlite"))
    con.row_factory = sqlite3.Row
    con.executescript(SCHEMA)
    con.executemany("INSERT OR REPLACE INTO pipelines VALUES (?, ?, ?)",
                    [(k, p["label"], p["version"]) for k, p in PIPELINES.items()])
    con.commit()
    return con


def create_run(con, pipeline, run_name, params, outdir=None):
    cur = con.execute(
        "INSERT INTO runs (pipeline, run_name, params, outdir, created_at) VALUES (?, ?, ?, ?, ?)",
        (pipeline, run_name, json.dumps(params), outdir,
         datetime.now(timezone.utc).isoformat(timespec="seconds")))
    con.commit()
    return cur.lastrowid


def list_runs(con, pipeline=None):
    sql, args = "SELECT * FROM runs", ()
    if pipeline:
        sql, args = sql + " WHERE pipeline = ?", (pipeline,)
    return [dict(r) for r in con.execute(sql + " ORDER BY run_id DESC", args)]


def get_run(con, run_id):
    row = con.execute("SELECT * FROM runs WHERE run_id = ?", (run_id,)).fetchone()
    return dict(row) if row else None


def set_outdir(con, run_id, outdir):
    con.execute("UPDATE runs SET outdir = ? WHERE run_id = ?", (outdir, run_id))
    con.commit()
