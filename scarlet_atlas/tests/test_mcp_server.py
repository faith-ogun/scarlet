"""Start the real server as a subprocess over stdio and call tools through the MCP SDK client."""

import asyncio
import json
import os
import sys

import pytest

from mcp import ClientSession, StdioServerParameters, stdio_client

EXPECTED_TOOLS = {"atlas_overview", "find_elements", "element", "linked_genes", "linked_elements",
                  "differential", "subtype_sets", "tumour_vs_normal", "risk_regions"}


def _payload(res):
    sc = getattr(res, "structured_content", None)
    if sc is None:
        sc = getattr(res, "structuredContent", None)
    if sc is None:
        sc = json.loads(res.content[0].text)
    if isinstance(sc, dict) and set(sc) == {"result"}:
        sc = sc["result"]
    return sc


def _is_error(res):
    return bool(getattr(res, "is_error", None) or getattr(res, "isError", None))


async def _session_calls(data_dir):
    env = {k: v for k, v in os.environ.items() if not k.startswith("SCARLET_")}
    env["SCARLET_DATA_DIR"] = data_dir
    params = StdioServerParameters(command=sys.executable, args=["-m", "scarlet_atlas.mcp_server"], env=env)
    async with stdio_client(params) as (read, write):
        async with ClientSession(read, write) as session:
            await session.initialize()
            tools = await session.list_tools()
            names = {t.name for t in tools.tools}
            links = await session.call_tool("linked_genes", {"element_id": "chr11:69515134-69515634"})
            her2 = await session.call_tool("subtype_sets", {"subtype": "HER2", "direction": "opened", "limit": 3})
            bad = await session.call_tool("element", {"element_id": "not-an-element"})
            return names, links, her2, bad


def test_server_over_stdio(data_dir):
    names, links, her2, bad = asyncio.run(asyncio.wait_for(_session_calls(data_dir), timeout=180))
    assert names == EXPECTED_TOOLS

    assert not _is_error(links)
    r = {x["gene"]: x["correlation"] for x in _payload(links)["links"]}
    assert round(r["CCND1"], 3) == 0.668 and round(r["LTO1"], 3) == 0.677

    assert not _is_error(her2)
    p = _payload(her2)
    assert p["n_regions"] == 4_280 and p["n_returned"] == 3

    assert _is_error(bad)
    assert "not an atlas element id" in bad.content[0].text
