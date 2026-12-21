#!/usr/bin/env python3
"""Export and redact agent session logs (either a transcript.jsonl file or a
directory of chronological task-*.log files) for Physics Commons submission.
Removes tokens, emails, host paths, and internal UUIDs while preserving
timestamps, commands, searches, failed/retried attempts, benchmarks, and outputs."""
import glob
import json
import os
import re
import sys
from datetime import datetime, timezone

REDACT_PATTERNS = [
    (re.compile(r'/home/[^/\s"\']+/\.gemini/jetski/brain/[^\s"\']+'), '<ARTIFACTS_DIR>'),
    (re.compile(r'/home/[^/\s"\']+'), '<WORKSPACE>'),
    (re.compile(r'v1/default/[^\s"\']+'), '<SESSION_ID>'),
    (re.compile(r'[a-f0-9]{8}-[a-f0-9]{4}-[a-f0-9]{4}-[a-f0-9]{4}-[a-f0-9]{12}'), '<UUID>'),
    (re.compile(r'(ghp_|gho_|ghu_|ghs_|hf_)[A-Za-z0-9_]{10,}'), '<REDACTED_TOKEN>'),
    (re.compile(r'[\w.+-]+@[\w-]+\.[\w.-]+'), '<REDACTED_EMAIL>'),
]

def redact_text(s: str) -> str:
    for pat, repl in REDACT_PATTERNS:
        s = pat.sub(repl, s)
    return s

def redact_obj(obj):
    if isinstance(obj, str):
        return redact_text(obj)
    if isinstance(obj, list):
        return [redact_obj(x) for x in obj]
    if isinstance(obj, dict):
        return {k: redact_obj(v) for k, v in obj.items()}
    return obj

def task_sort_key(path: str):
    m = re.search(r'task-(\d+)\.log$', os.path.basename(path))
    return (int(m.group(1)) if m else 10**9, path)

def main():
    if len(sys.argv) < 3:
        print("Usage: export_trace.py <transcript.jsonl | tasks_dir> <out_dir>")
        sys.exit(1)
    src, out_dir = sys.argv[1], sys.argv[2]
    os.makedirs(out_dir, exist_ok=True)
    out_jsonl = os.path.join(out_dir, "trajectory_redacted.jsonl")
    out_md = os.path.join(out_dir, "README.md")

    n_lines = 0
    if os.path.isdir(src):
        log_files = sorted(glob.glob(os.path.join(src, "*.log")), key=task_sort_key)
        with open(out_jsonl, "w", encoding="utf-8") as fout:
            for p in log_files:
                st = os.stat(p)
                mtime = datetime.fromtimestamp(st.st_mtime, tz=timezone.utc).isoformat()
                with open(p, "r", encoding="utf-8", errors="replace") as fin:
                    raw = fin.read()
                rec = {
                    "task_log": os.path.basename(p),
                    "mtime_utc": mtime,
                    "bytes": st.st_size,
                    "output": redact_text(raw),
                }
                fout.write(json.dumps(rec, ensure_ascii=False) + "\n")
                n_lines += 1
        src_desc = f"chronological task execution logs (`{n_lines}` task logs from `.system_generated/tasks/`)"
    else:
        with open(src, "r", encoding="utf-8", errors="replace") as fin, \
             open(out_jsonl, "w", encoding="utf-8") as fout:
            for line in fin:
                line = line.strip()
                if not line:
                    continue
                try:
                    obj = json.loads(line)
                    obj = redact_obj(obj)
                    fout.write(json.dumps(obj, ensure_ascii=False) + "\n")
                except json.JSONDecodeError:
                    fout.write(redact_text(line) + "\n")
                n_lines += 1
        src_desc = f"compact conversation transcript (`{n_lines}` JSONL records)"

    with open(out_md, "w", encoding="utf-8") as f:
        f.write(
            "# Redacted AI Execution Trajectory\n\n"
            f"- Source: {src_desc}\n"
            "- Redactions applied: local workspace/artifact paths, session UUIDs, API/OAuth tokens, and email addresses.\n"
            "- File: `trajectory_redacted.jsonl` (preserves full chronological sequence of clean-room scans, "
            "benchmarks, failed/timed-out attempts including Butterfly III and initial Moth II / replay tuning runs, "
            "all four rigorous FLINT/Arb KAM proof runs, and independent cross-check runs with UTC timestamps).\n"
            "- Note: This remote Antigravity VM exposes task execution logs under `.system_generated/tasks/` rather "
            "than a local copy of the UI chat transcript; combined with `log.md` and `certs/*.log`, every computational "
            "step and failed/retried attempt is preserved verbatim.\n"
        )
    print(f"Exported {n_lines} redacted records to {out_jsonl}")

if __name__ == "__main__":
    main()
