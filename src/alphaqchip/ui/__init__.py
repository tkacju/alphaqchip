"""Local web UI over discovery campaigns: intake, workload plan, evidence (docs/ui.md).

Standard library only: an HTTP server on 127.0.0.1 and one static page. Campaigns
run as subprocesses of the CLI, so the UI and a cluster share one code path.
"""
