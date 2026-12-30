"""Start installed ASKCOS backends on demand in the Ubuntu Docker engine."""
import shutil
import subprocess
import threading
import time
from pathlib import Path

from askcos_api import AskcosError, required_modules


# Exact Docker names from the 09.askcos deployment. Never accept commands from the UI.
MODULES = frozenset("""
atom_map_indigo atom_map_rxnmapper atom_map_wln cluster context_recommender context_quarc
count_analogs descriptors fast_filter fastsolv forward_augmented_transformer forward_graph2smiles
forward_wldn5 general_selectivity impurity_predictor molecular_complexity ocsr_molscribe
pathway_ranker pmi_calculator qm_descriptors reaction_class retro_augmented_transformer
retro_exact_match retro_graph2smiles retro_retrosim retro_template_enumeration
retro_template_relevance scscore site_selectivity solubility solubility_fusion_cycle
expand_one mcts retro_star value_network
""".split())
CORE = ["deploy-mongo-1", "deploy-rabbitmq-1", "deploy-redis-1", "deploy-app-1",
        "deploy-celery_workers-1", "deploy-web-1"]
# Reserve space for model loading on the 15 GB Ubuntu VM.
LARGE = {"retro_template_relevance": 3900, "value_network": 1800,
         "retro_augmented_transformer": 3000, "forward_augmented_transformer": 2600,
         "retro_graph2smiles": 2800, "forward_graph2smiles": 2800, "qm_descriptors": 3200,
         "retro_retrosim": 4200, "context_quarc": 1500, "solubility": 2200,
         "atom_map_rxnmapper": 1800, "ocsr_molscribe": 2200, "forward_wldn5": 1100,
         "impurity_predictor": 1400, "general_selectivity": 1600}
LIGHT = {"expand_one", "mcts", "retro_star", "scscore", "atom_map_indigo", "molecular_complexity"}


def available_mb():
    try:
        return int(Path("/proc/meminfo").read_text().split("MemAvailable:")[1].split()[0]) // 1024
    except (OSError, ValueError, IndexError):
        return 65536


def docker(*args):
    try:
        r = subprocess.run(["docker", *args], capture_output=True, text=True, timeout=65)
    except (OSError, subprocess.TimeoutExpired) as e:
        raise AskcosError("Ubuntu의 Docker 응답을 확인하세요.") from e
    if r.returncode:
        raise AskcosError("Docker 실행 오류 · " + r.stderr.strip()[:320])
    return r.stdout.strip()


class Services:
    def __init__(self, client, manage):
        self.client = client
        self.manage = manage and bool(shutil.which("docker"))
        self.lock = threading.Lock()
        self.started = []
        self.busy = ""

    def status(self):
        info = self.client.status()
        info.update(manage=self.manage, busy=self.busy, started=self.started.copy(),
                    available_mb=available_mb() if self.manage else None)
        return info

    def connect(self):
        if not self.manage:
            raise AskcosError("자동 시작은 09.askcos가 설치된 Ubuntu에서 실행할 때 지원합니다.")
        present = self._containers()
        if "deploy-app-1" not in present:
            raise AskcosError("09.askcos의 기본 배포를 찾을 수 없습니다. ASKCOS를 직접 실행하세요.")
        core = [c for c in CORE if c in present and present[c] != "running"]
        if core:
            docker("start", *core)
        for _ in range(35):
            if self.client.status()["online"]:
                return
            time.sleep(1)
        raise AskcosError("09.askcos API가 응답하지 않습니다. Ubuntu에서 deploy-app-1과 DB를 확인하세요.")

    @staticmethod
    def _containers():
        listing = docker("ps", "-a", "--format",
                         '{{.Names}} {{.State}} {{.Image}} {{.Label "com.docker.compose.project"}}')
        known = {}
        for line in listing.splitlines():
            name, state, image, *project = line.split()
            if name in CORE:
                if project != ["deploy"]:
                    continue
                expected = {"deploy-mongo-1":"mongo:", "deploy-rabbitmq-1":"rabbitmq:",
                            "deploy-redis-1":"redis:"}.get(name, "askcos")
                if expected not in image.lower():
                    continue
                known[name] = state
            elif name in MODULES and "askcos" in image.lower():
                known[name] = state
        return known

    def release(self, keep=()):
        for name in self.started.copy():
            if name not in keep:
                docker("stop", "-t", "5", name)
                self.started.remove(name)

    def _prepare(self, modules):
        if not self.manage:
            return
        if not set(modules) <= MODULES:
            raise AskcosError("등록되지 않은 서비스입니다.")
        present = self._containers()
        missing = set(modules) - present.keys()
        if missing:
            raise AskcosError("09.askcos에서 찾을 수 없는 모듈 · " + ", ".join(sorted(missing)))
        for name in modules:
            if present[name] == "running":
                continue
            need = LARGE.get(name, 220 if name in LIGHT else 900)
            if available_mb() < need + 1400:
                self.busy = "메모리 확보 중 · 사용하지 않는 모델 종료"
                self.release(modules)
            if available_mb() < need + 500:
                raise AskcosError(f"{name} 시작에 필요한 여유 메모리가 부족합니다. 사용 중인 다른 모델을 종료하세요.")
            self.busy = "모델 시작 중 · " + name
            docker("start", name)
            if name not in self.started:
                self.started.append(name)
            self._wait([name])
        if modules:
            self._wait(modules)

    def _wait(self, modules):
        until = time.monotonic() + 135
        while True:
            states = self.client.status().get("modules", {})
            pending = [m for m in modules if not states.get(m)]
            if not pending:
                return
            self.busy = "모델 준비 중 · " + ", ".join(pending)
            if time.monotonic() > until or any(self._containers().get(n) != "running" for n in pending):
                raise AskcosError("모델이 준비되지 않았습니다 · " + ", ".join(pending))
            time.sleep(1.2)

    def predict(self, action, payload):
        modules = list(dict.fromkeys(required_modules(action, payload)))
        if not modules:
            return self.client.run(action, payload)
        # Serialize model changes and prediction, so a second tab cannot evict an active model.
        with self.lock:
            try:
                self.busy = "모델 확인 중"
                self._prepare(modules)
                self.busy = "분석 중 · " + action
                return self.client.run(action, payload)
            finally:
                self.busy = ""
