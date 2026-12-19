"""Talk to the MCP server the way another agent's client would.

Not a unit test of the tool functions -- tests/test_roundtrip.py covers those
through lasprotacs.api.  This spawns the server as a subprocess and speaks raw
stdio JSON-RPC at it, because the things that break a server for a stranger's
agent are the handshake, the tool schemas and the serialisation, none of which
an in-process call exercises.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

mcp = pytest.importorskip("mcp", reason="the MCP server is an optional extra: pip install '.[agent]'")

ROOT = Path(__file__).resolve().parent.parent
POMALIDOMIDE = "O=C1CC[C@@H](N2C(=O)c3cccc([*:2])c3C2=O)C(=O)N1"


class Client:
    """The smallest MCP client that can hold a conversation."""

    def __init__(self) -> None:
        env = dict(os.environ)
        env["PYTHONPATH"] = str(ROOT / "src") + os.pathsep + env.get("PYTHONPATH", "")
        self.proc = subprocess.Popen(
            [sys.executable, "-m", "lasprotacs.mcp_server"],
            stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            text=True, bufsize=1, cwd=ROOT, env=env,
        )

    def send(self, obj: dict) -> None:
        assert self.proc.stdin
        self.proc.stdin.write(json.dumps(obj) + "\n")
        self.proc.stdin.flush()

    def read(self) -> dict:
        assert self.proc.stdout
        while True:
            line = self.proc.stdout.readline()
            if not line:
                err = self.proc.stderr.read() if self.proc.stderr else ""
                raise AssertionError(f"server closed the pipe: {err[-800:]}")
            line = line.strip()
            if line.startswith("{"):
                return json.loads(line)

    def initialize(self) -> dict:
        self.send({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {
            "protocolVersion": "2025-06-18", "capabilities": {},
            "clientInfo": {"name": "pytest", "version": "0"}}})
        result = self.read()["result"]
        self.send({"jsonrpc": "2.0", "method": "notifications/initialized"})
        return result

    def tools(self) -> list[dict]:
        self.send({"jsonrpc": "2.0", "id": 2, "method": "tools/list"})
        return self.read()["result"]["tools"]

    def call(self, name: str, arguments: dict, call_id: int = 3) -> dict:
        self.send({"jsonrpc": "2.0", "id": call_id, "method": "tools/call",
                   "params": {"name": name, "arguments": arguments}})
        result = self.read()["result"]
        if result.get("structuredContent"):
            return result["structuredContent"]
        return json.loads(result["content"][0]["text"])

    def close(self) -> None:
        if self.proc.stdin:
            self.proc.stdin.close()
        self.proc.terminate()
        self.proc.wait(timeout=10)


@pytest.fixture(scope="module")
def client():
    c = Client()
    c.initialize()
    yield c
    c.close()


def test_the_handshake_hands_over_the_brief(client):
    """An agent meeting this server has read nothing else, so the brief has to
    arrive with the handshake and has to say what the tools cannot do."""
    c = Client()
    info = c.initialize()
    try:
        assert info["serverInfo"]["name"] == "las-protacs"
        brief = info.get("instructions") or ""
        assert "ternary complex" in brief, "the brief must say no geometry is modelled"
        assert "0.61" in brief, "the brief must give the honest AUROC"
        assert "[*:1]" in brief, "the brief must say how attachment points are marked"
    finally:
        c.close()


def test_every_tool_is_described_well_enough_to_choose_between(client):
    tools = client.tools()
    names = {t["name"] for t in tools}
    assert {"shelf", "decompose_degrader", "check_join", "propose_designs"} <= names
    for t in tools:
        assert len(t.get("description", "")) > 120, f"{t['name']} needs a usable description"
        assert "inputSchema" in t


def test_shelf_answers_a_cold_start(client):
    out = client.call("shelf", {})
    assert out["ok"] and out["linkers"] > 2000
    assert out["linker_chemotypes"]
    assert any("ternary" in s for s in out["limits"])


def test_a_refusal_survives_the_round_trip(client):
    out = client.call("check_join", {
        "warhead": "CC(=O)Nc1ccc(N[*:1])cc1",
        "linker": "O=C(CC[*:2])N[*:1]",
        "e3": POMALIDOMIDE,
    }, call_id=4)
    assert out["allowed"] is False
    assert "hydrazine" in out["reason"]


def test_a_design_run_comes_back_small(client):
    """The point of the cap: a tool that returns a whole design set is a tool
    an agent cannot afford to call twice."""
    out = client.call("propose_designs", {
        "warhead": "Cc1sc2c(c1C)C(c1ccc(Cl)cc1)=N[C@@H]([*:1])c1nnc(C)n1-2",
        "e3": POMALIDOMIDE, "limit": 3,
    }, call_id=5)
    assert out["ok"] and len(out["designs"]) <= 3
    assert out["funnel"]["built"] >= len(out["designs"])
    assert len(json.dumps(out)) < 40000, "a reply this size does not belong in a context window"
