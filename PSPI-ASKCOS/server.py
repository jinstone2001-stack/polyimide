"""Loopback-only PSPI workbench, paired with the local ASKCOS v2 gateway."""
import argparse
import json
import mimetypes
import sys
from functools import lru_cache
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import urlencode, urlsplit, parse_qs
from urllib.request import Request, build_opener, ProxyHandler, HTTPRedirectHandler

from askcos_api import Askcos, AskcosError
from services import Services

ROOT = Path(__file__).resolve().parent
FILES = {"index.html", "engine.js", "app.js", "synthesis.js", "workbench.css"}
API = "http://127.0.0.1:9100"
PORT = 8765
LIMIT = 8 * 1024 * 1024


class NoRedirect(HTTPRedirectHandler):
    def redirect_request(self, *args, **kwargs):
        return None


local = build_opener(ProxyHandler({}), NoRedirect())


def molecule(value, reaction=False):
    if (not isinstance(value, str) or not value.strip() or len(value) > 2500
            or any(c.isspace() for c in value) or "*" in value
            or (not reaction and ">" in value)):
        raise AskcosError("결합점(*)이 없는 유효한 소분자 SMILES를 입력하세요.")
    return value


@lru_cache(maxsize=768)
def canonical(s):
    s = molecule(s)
    req = Request(API + "/api/rdkit/canonicalize", json.dumps({"smiles": s}).encode(),
                  {"Content-Type": "application/json"})
    with local.open(req, timeout=12) as res:
        parsed = json.load(res)
    if not parsed.get("smiles") or parsed.get("error") or "*" in parsed["smiles"]:
        raise AskcosError("RDKit이 구조를 읽지 못했습니다. SMILES와 결합점을 확인하세요.")
    return parsed["smiles"]


@lru_cache(maxsize=192)
def draw(smiles, mapped):
    query = urlencode(dict(smiles=molecule(smiles, True), svg="false",
                           input_type="reaction" if ">" in smiles else "chemical",
                           size=330, draw_map="true" if mapped else "false"))
    with local.open(API + "/api/v2/draw?" + query, timeout=15) as res:
        png = res.read(3_000_000)
    if not png.startswith(b"\x89PNG"):
        raise AskcosError("구조를 그리지 못했습니다.")
    return png


def verify(payload):
    if not isinstance(payload, dict) or not isinstance(payload.get("options", {}), dict):
        raise AskcosError("분석 설정을 다시 확인하세요.")
    for field in ("smiles", "products", "reactants", "solvent", "reagents"):
        if field in payload and payload[field] != "":
            canonical(molecule(payload[field]))
    if "reaction" in payload:
        pieces = molecule(payload["reaction"], True).split(">")
        if len(pieces) != 3 or not pieces[0] or not pieces[2]:
            raise AskcosError("반응식은 반응물>>생성물 형식입니다.")
        for part in pieces:
            if part:
                canonical(part)
    for key in ("banned_chemicals", "custom_buyables", "banned_reactions"):
        entries = payload.get("options", {}).get(key, [])
        if not isinstance(entries, list) or len(entries) > 50:
            raise AskcosError("입력 목록은 최대 50개까지 지원합니다.")
        for entry in entries:
            if key == "banned_reactions":
                verify({"reaction": entry})
            else:
                canonical(molecule(entry))


def handle(action, payload, services):
    if action in {"connect", "release"}:
        with services.lock:
            if action == "connect":
                services.connect()
            else:
                services.release()
        return services.status()
    if action == "canonicalize":
        return {"data": {"smiles": canonical(molecule(payload.get("smiles")))}}
    verify(payload)
    result = services.predict(action, payload)
    if action == "forward" and payload.get("products"):
        target = canonical(payload["products"])
        for row in result["data"]:
            try:
                row["target_match"] = canonical(row["outcome"]) == target
            except (AskcosError, KeyError, OSError):
                row["target_match"] = None
    return result


class Handler(BaseHTTPRequestHandler):
    def log_message(self, *args):
        # Do not log queries containing structures.
        pass

    def send(self, data, mime="application/json", status=200):
        if mime == "application/json":
            data = json.dumps(data, ensure_ascii=False, allow_nan=False).encode()
        self.send_response(status)
        self.send_header("Content-Type", mime + ("; charset=utf-8" if mime != "image/png" else ""))
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        self.send_header("Referrer-Policy", "no-referrer")
        self.send_header("Content-Security-Policy", "default-src 'self'; img-src 'self' data: blob:; "
                         "style-src 'self' 'unsafe-inline'; base-uri 'none'; frame-ancestors 'none'; form-action 'self'")
        self.end_headers()
        self.wfile.write(data)

    def authorized(self, post=False):
        host = self.headers.get("Host")
        port = self.server.server_port
        origin = self.headers.get("Origin")
        return (host in {f"localhost:{port}", f"127.0.0.1:{port}"}
                and (not origin or origin == f"http://{host}")
                and (not post or (self.headers.get("X-PSPI") == "1"
                                 and self.headers.get_content_type() == "application/json")))

    def do_GET(self):
        if not self.authorized():
            return self.send({"error": "로컬 주소로 접속하세요."}, status=403)
        url = urlsplit(self.path)
        name = "index.html" if url.path == "/" else url.path[1:]
        try:
            if name in FILES:
                return self.send((ROOT / name).read_bytes(), mimetypes.guess_type(name)[0])
            if name == "data.js":
                return self.send(self.server.model, "text/javascript")
            if name == "api/status":
                return self.send(self.server.services.status())
            if name == "api/health":
                return self.send({"app": "pspi-askcos", "version": 1})
            if name == "api/draw":
                q = parse_qs(url.query)
                return self.send(draw(q.get("s", [""])[0], q.get("map") == ["1"]), "image/png")
            if name == "favicon.ico":
                return self.send(b"", "image/png", 204)
            self.send({"error": "찾을 수 없는 경로입니다."}, status=404)
        except (BrokenPipeError, ConnectionResetError):
            pass
        except (AskcosError, OSError, ValueError):
            self.send({"error": "09.askcos에 연결할 수 없습니다."}, status=503)

    def do_POST(self):
        if self.path != "/api/run" or not self.authorized(True):
            return self.send({"error": "로컬 앱에서만 실행할 수 있습니다."}, status=403)
        try:
            size = int(self.headers.get("Content-Length", "0"))
            if not 0 < size <= LIMIT:
                return self.send({"error": "요청 크기를 확인하세요. 최대 8 MB입니다."}, status=413)
            obj = json.loads(self.rfile.read(size))
            if not isinstance(obj, dict) or not isinstance(obj.get("action"), str) or not isinstance(obj.get("payload", {}), dict):
                raise ValueError
            self.send(handle(obj["action"], obj.get("payload", {}), self.server.services))
        except (BrokenPipeError, ConnectionResetError):
            pass
        except AskcosError as exc:
            self.send({"error": str(exc)[:650]}, status=422)
        except (ValueError, TypeError, KeyError, IndexError, AttributeError, RecursionError):
            self.send({"error": "입력 또는 모델 응답의 형식을 확인하세요."}, status=400)
        except OSError:
            self.send({"error": "09.askcos 연결 오류 · 연결 상태를 확인하고 다시 시도하세요."}, status=503)


def create_server(port=PORT, manage=True):
    server = ThreadingHTTPServer(("127.0.0.1", port), Handler)
    server.services = Services(Askcos(), manage)
    data, chemistry = [(ROOT/f).read_bytes() for f in ("model.json", "chemistry.json")]
    if json.loads(data)["sig"] != json.loads(chemistry)["sig"]:
        raise SystemExit("모델 목록이 바뀌었습니다. prepare.py를 먼저 실행하세요.")
    server.model = b"const M=" + data + b";const CHEM=" + chemistry + b";const EMBED=null;"
    return server


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--port", default=PORT, type=int)
    parser.add_argument("--no-manage", action="store_true")
    args = parser.parse_args()
    with create_server(args.port, not args.no_manage and sys.platform == "linux") as httpd:
        print(f"PSPI + ASKCOS  http://127.0.0.1:{args.port}   Ctrl+C to close", flush=True)
        try:
            httpd.serve_forever()
        except KeyboardInterrupt:
            print("Stopping PSPI workbench")
