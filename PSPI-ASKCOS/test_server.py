"""Local UI boundary checks. No external models, credentials or Docker required."""
import http.client
import json
import threading
import unittest
from unittest.mock import Mock, patch

from askcos_api import AskcosError
from server import create_server
from services import Services


class WebTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.server = create_server(0, manage=False)
        cls.thread = threading.Thread(target=cls.server.serve_forever, daemon=True)
        cls.thread.start()

    @classmethod
    def tearDownClass(cls):
        cls.server.shutdown()
        cls.thread.join()
        cls.server.server_close()

    def request(self, path, data=None, **headers):
        client = http.client.HTTPConnection("127.0.0.1", self.server.server_port, timeout=5)
        try:
            if data is not None:
                headers.setdefault("Content-Type", "application/json")
                client.request("POST", path, json.dumps(data), headers)
            else:
                client.request("GET", path, headers=headers)
            r = client.getresponse()
            return r.status, r.read()
        finally:
            client.close()

    def call(self, action, **payload):
        return self.request("/api/run", {"action":action,"payload":payload}, **{"X-PSPI":"1"})

    def test_local_files(self):
        for name in ["", "index.html", "data.js", "app.js", "synthesis.js", "workbench.css", "engine.js"]:
            with self.subTest(name):
                status, data = self.request("/"+name)
                self.assertEqual(status, 200)
                self.assertGreater(len(data), 1000)
        self.assertEqual(json.loads(self.request("/api/health")[1])["app"], "pspi-askcos")

    def test_private_files_are_not_served(self):
        for path in ["/_live/forward.json", "/.env", "/../README.md", "/server.py", "/%2e%2e/index.html"]:
            self.assertEqual(self.request(path)[0], 404)

    def test_request_boundaries(self):
        self.assertEqual(self.request("/", Host="other.invalid")[0], 403)
        self.assertEqual(self.request("/api/run", {"action":"release"})[0], 403)
        self.assertEqual(self.request("/api/run", {}, Origin="https://other.invalid", **{"X-PSPI":"1"})[0], 403)
        self.assertEqual(self.request("/api/run", {}, **{"X-PSPI":"1","Content-Type":"text/plain"})[0], 403)
        self.assertEqual(self.request("/api/run", {}, **{"X-PSPI":"1","Content-Length":"9000000"})[0], 413)

    def test_invalid_structure_rejected_before_prediction(self):
        for action, payload in [("canonicalize", {"smiles":"*CC*"}), ("buyables", {"smiles":"C C"}),
                                ("feasibility", {"reaction":"CH3>CO"}), ("connect", {}),
                                ("tree", {"options":{"banned_chemicals":["CC"]*51}}),
                                ("not_a_model", {})]:
            with self.subTest(action):
                self.assertEqual(self.call(action, **payload)[0], 422)

    def test_disconnected(self):
        with patch("server.local.open", side_effect=OSError("unavailable")):
            self.assertEqual(self.call("history", smiles="CCCCO")[0], 503)
            self.assertEqual(self.request("/")[0], 200)


class ModelManagement(unittest.TestCase):
    @patch("services.docker")
    def test_unrelated_containers(self, docker):
        docker.return_value = ("deploy-web-1 exited custom:2 deploy\n"
                               "deploy-app-1 exited myapp:3 deploy\n"
                               "deploy-mongo-1 running mongo:6 other\n"
                               "scscore running local/askcosv2/scscore:1\n"
                               "fast_filter running unrelated:2")
        self.assertEqual(Services._containers(), {"scscore":"running"})
        s = Services(Mock(), True)
        s.manage = True
        with self.assertRaises(AskcosError):
            s.connect()
        self.assertTrue(all(c.args[0]=="ps" for c in docker.call_args_list))

    @patch("services.docker")
    def test_release_only_owns_new_models(self,docker):
        s = Services(Mock(), True)
        s.manage = True
        s._containers = lambda: {"scscore":"running","fast_filter":"exited"}
        s._wait = Mock()
        with patch("services.available_mb", return_value=4096):
            s._prepare(["scscore","fast_filter"])
        self.assertEqual(s.started, ["fast_filter"])
        s.release()
        self.assertEqual(s.started, [])
        self.assertEqual([c.args for c in docker.call_args_list],
                         [("start","fast_filter"),("stop","-t","5","fast_filter")])


if __name__ == "__main__":
    unittest.main()
