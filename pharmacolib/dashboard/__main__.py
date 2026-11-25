"""Run the local dashboard with ``python -m pharmacolib.dashboard``."""
from __future__ import annotations

import argparse
import ipaddress
import os

from .app import create_app


def main() -> None:
    parser = argparse.ArgumentParser(description="Local Pharmacolibrary pipeline dashboard")
    parser.add_argument("--host", default="127.0.0.1",
                        help="bind address (default: localhost; remote bind needs a dashboard token)")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()

    try:
        local = ipaddress.ip_address(args.host).is_loopback or args.host.lower() == "localhost"
    except ValueError:
        local = False
    token = os.environ.get("PHARMACOLIB_DASHBOARD_TOKEN", "")
    if not local and not token:
        parser.error("non-local binding requires PHARMACOLIB_DASHBOARD_TOKEN")

    app = create_app({"DASHBOARD_TOKEN": token})
    if not local:
        print("WARNING: use a trusted network and TLS-terminating reverse proxy for shared access.",
              flush=True)
    # The dispatcher runs independently of browser polling. For a shared deployment, run the
    # exported WSGI app behind the organization's WSGI server and authenticated TLS proxy.
    app.run(host=args.host, port=args.port, debug=False, threaded=True)


if __name__ == "__main__":
    main()
