#!/usr/bin/env python3
"""Serve Luna Online and relay Moonbeam requests on loopback."""
import argparse
from collections import defaultdict
from functools import lru_cache, partial
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
from pathlib import Path
import shutil
import ssl
import sys
from time import sleep
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode, urlsplit
from urllib.request import HTTPRedirectHandler, HTTPSHandler, build_opener

NSRR = "https://sleepdata.org"
MANIFEST = "https://raw.githubusercontent.com/remnrem/luna-api/main/nsrr/MANIFEST"
PAGE_SIZE = 50


class HTTPSRedirects(HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        if urlsplit(newurl).scheme != "https":
            raise ValueError("The download redirected to a non-HTTPS URL.")
        return super().redirect_request(req, fp, code, msg, headers, newurl)


def tls_context(intermediate=None):
    if intermediate:
        context = ssl.create_default_context()
        context.verify_flags &= ~getattr(ssl, "VERIFY_X509_PARTIAL_CHAIN", 0)
        context.load_verify_locations(cafile=str(intermediate))
        return context
    if sys.platform in ("darwin", "win32"):
        try:
            import truststore
        except ImportError:
            pass
        else:
            return truststore.SSLContext(ssl.PROTOCOL_TLS_CLIENT)
    return ssl.create_default_context()


upstream = build_opener(HTTPSRedirects(), HTTPSHandler(context=tls_context()))


@lru_cache(maxsize=1)
def manifest():
    recordings = defaultdict(list)
    with upstream.open(MANIFEST, timeout=30) as response:
        for line in response:
            fields = line.decode("utf-8").strip().split("\t")
            if len(fields) != 5 or fields[0].startswith("#"):
                continue
            dataset, visit, identifier, edf, annotations = fields
            recordings[dataset].append((visit, identifier, [edf] + (
                [] if annotations == "." else annotations.split(","))))
    return recordings


def api(endpoint, token, **params):
    url = f"{NSRR}/api/v1/{endpoint}.json?" + urlencode(dict(params, auth_token=token))
    with upstream.open(url, timeout=30) as response:
        return json.load(response)


def datasets(token):
    if not api("account/profile", token).get("authenticated"):
        raise ValueError("NSRR rejected the token.")
    allowed = set()
    page = 1
    while True:
        sleep(0.15)
        rows = api("datasets", token, page=page)
        allowed.update(row["slug"] for row in rows if row.get("slug"))
        if len(rows) < 10:
            return sorted(allowed & manifest().keys())
        page += 1


class Handler(SimpleHTTPRequestHandler):
    def __init__(self, *args, viewer_origin=None, **kwargs):
        self.viewer_origin = viewer_origin
        super().__init__(*args, **kwargs)

    def respond(self, data, status=200):
        body = json.dumps(data).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        if self.path == "/moonbeam/status":
            self.respond({"moonbeam": True})
        elif self.viewer_origin:
            self.respond({"error": "Unknown Moonbeam request."}, 404)
        else:
            super().do_GET()

    def do_POST(self):
        host = self.headers.get("Host")
        port = self.server.server_port
        origin = self.viewer_origin
        if origin is None and host in (f"127.0.0.1:{port}", f"localhost:{port}"):
            origin = f"http://{host}"
        if not origin or self.headers.get("Origin") != origin:
            self.respond({"error": "Moonbeam requires the configured viewer origin."}, 403)
            return
        try:
            size = int(self.headers.get("Content-Length", "0"))
            if not 0 < size <= 8192 or self.headers.get_content_type() != "application/json":
                raise ValueError("Invalid Moonbeam request.")
            data = json.loads(self.rfile.read(size))
            token = data.get("token", "").strip()
            if self.path == "/moonbeam/connect":
                if not token:
                    raise ValueError("Enter your NSRR token.")
                self.respond({"datasets": datasets(token)})
            elif self.path == "/moonbeam/list":
                query = data["query"].casefold()
                rows = [(i, visit, identifier, [Path(file).name for file in files])
                        for i, (visit, identifier, files) in enumerate(manifest().get(data["dataset"], []))
                        if query in f"{visit} {identifier}".casefold()]
                start = max(0, int(data["page"])) * PAGE_SIZE
                self.respond({"rows": rows[start:start + PAGE_SIZE], "total": len(rows), "size": PAGE_SIZE})
            elif self.path == "/moonbeam/file":
                if not token:
                    raise ValueError("Enter your NSRR token.")
                self.download(data, token)
            else:
                self.respond({"error": "Unknown Moonbeam request."}, 404)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except HTTPError as error:
            self.respond({"error": f"NSRR returned HTTP {error.code}. Check your token and dataset access."}, 502)
        except URLError as error:
            message = ("Python could not verify the upstream TLS certificate. On macOS or Windows, "
                       "install truststore in the Python environment running the relay and restart it."
                       if isinstance(error.reason, ssl.SSLCertVerificationError)
                       else "Could not reach the Moonbeam service upstream.")
            self.respond({"error": message}, 502)
        except (TimeoutError, OSError):
            self.respond({"error": "Could not reach the Moonbeam service upstream."}, 502)
        except (KeyError, IndexError, TypeError, AttributeError, ValueError) as error:
            message = str(error) if type(error) is ValueError else "Invalid Moonbeam request."
            self.respond({"error": message}, 400)

    def download(self, data, token):
        dataset = data["dataset"]
        index, file = int(data["index"]), int(data["file"])
        if index < 0 or file < 0:
            raise ValueError("Invalid Moonbeam file selection.")
        path = manifest()[dataset][index][2][file].lstrip("/")
        url = f"{NSRR}/datasets/{quote(dataset, safe='')}/files/a/{quote(token, safe='')}/m/nsrr-lunapi-v1/{quote(path)}"
        with upstream.open(url, timeout=120) as response:
            if response.headers.get_content_type() in ("text/html", "application/xhtml+xml"):
                raise ValueError("NSRR returned a web page. Check your access to this recording.")
            self.send_response(200)
            self.send_header("Content-Type", "application/octet-stream")
            self.send_header("Cache-Control", "no-store")
            if response.headers.get("Content-Length"):
                self.send_header("Content-Length", response.headers["Content-Length"])
            self.end_headers()
            try:
                shutil.copyfileobj(response, self.wfile)
            except OSError:
                self.close_connection = True


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--port", type=int, default=8766)
    parser.add_argument("--directory", type=Path, default=Path(__file__).resolve().parents[1] / "dist")
    parser.add_argument("--viewer-origin", help="HTTPS origin allowed through a reverse proxy")
    parser.add_argument("--tls-intermediate", type=Path, help="PEM intermediate for a server with an incomplete TLS chain")
    args = parser.parse_args()
    if args.viewer_origin:
        origin = urlsplit(args.viewer_origin)
        if origin.scheme != "https" or not origin.hostname or origin.username is not None or args.viewer_origin != f"https://{origin.netloc}":
            parser.error("--viewer-origin must be an HTTPS origin without a path, such as https://zzz-luna.org")
    handler = partial(Handler, directory=args.directory, viewer_origin=args.viewer_origin)
    if args.tls_intermediate:
        upstream = build_opener(HTTPSRedirects(), HTTPSHandler(context=tls_context(args.tls_intermediate)))
    with ThreadingHTTPServer(("127.0.0.1", args.port), handler) as server:
        print(f"Luna Online with Moonbeam: http://127.0.0.1:{server.server_port}/", flush=True)
        server.serve_forever()
