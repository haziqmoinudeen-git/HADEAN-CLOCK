"""Lightweight rooted-tree utilities for the braced clock analysis.

Parses Newick with optional MCMCtree calibration comments ([#n B{...}]) and
MCMCtree-annotated trees of the form "(A, B) 123" (node id after clade).
All distances are in substitutions per site; ages in Ga (Ma/1000).
"""
import re
from dataclasses import dataclass, field
from typing import Optional


@dataclass
class Node:
    name: str = ""
    length: float = 0.0          # branch length to parent
    children: list = field(default_factory=list)
    parent: Optional["Node"] = None
    tag: str = ""                # raw calibration comment, if any
    nid: Optional[int] = None    # MCMCtree node id

    def add(self, child):
        child.parent = self
        self.children.append(child)

    def tips(self):
        if not self.children:
            yield self
        else:
            for c in self.children:
                yield from c.tips()

    def walk(self):
        yield self
        for c in self.children:
            yield from c.walk()

    def path_to_root(self):
        n, d = self, 0.0
        while n.parent is not None:
            d += n.length
            n = n.parent
        return d

    def distance_to(self, other):
        """Distance to another node via LCA (branch lengths)."""
        anc = {n: i for i, n in enumerate(self.path_nodes())}
        n, d = other, 0.0
        while n not in anc:
            d += n.length
            n = n.parent
        return d + sum(m.length for m in self.path_nodes()[: anc[n]])

    def path_nodes(self):
        n, out = self, []
        while n is not None:
            out.append(n)
            n = n.parent
        return out


def _tokenize(s):
    """Yield (kind, value) tokens for Newick with optional comments."""
    i, n = 0, len(s)
    while i < n:
        c = s[i]
        if c in "(),;":
            yield (c, c)
            i += 1
        elif c == "[":
            j = s.index("]", i)
            yield ("tag", s[i:j + 1])
            i = j + 1
        elif c == ":":
            j = i + 1
            while j < n and s[j] not in ",();[":
                j += 1
            yield ("len", s[i + 1:j])
            i = j
        elif c.isspace():
            i += 1
        else:
            j = i
            while j < n and s[j] not in "(),;:[":
                j += 1
            tok = s[i:j].strip()
            if tok:
                yield ("name", tok)
            i = j


def parse_newick(s, annotated=False):
    """Parse a Newick string. If annotated=True, an integer following a
    closing parenthesis is interpreted as the MCMCtree node id."""
    toks = list(_tokenize(s.split("\n")[-1] if s.count("\n") else s))
    pos = 0

    def parse_clade():
        nonlocal pos
        node = Node()
        kind, val = toks[pos]
        if kind == "(":
            pos += 1
            while True:
                node.add(parse_clade())
                kind, val = toks[pos]
                pos += 1
                if kind == ",":
                    continue
                if kind == ")":
                    break
                raise ValueError(f"unexpected token {kind} {val}")
            # optional node id / name / tag after ')'
            while pos < len(toks) and toks[pos][0] in ("name", "tag"):
                k, v = toks[pos]
                if k == "tag":
                    node.tag = v
                elif annotated and v.isdigit():
                    node.nid = int(v)
                else:
                    node.name = v
                pos += 1
            return node
        if kind == "name":
            if annotated and val.isdigit() and pos + 1 < len(toks) and toks[pos + 1][0] == "name":
                node.nid = int(val)
                pos += 1
                node.name = toks[pos][1]
            else:
                node.name = val
            pos += 1
            if pos < len(toks) and toks[pos][0] == "len":
                node.length = float(toks[pos][1])
                pos += 1
            if pos < len(toks) and toks[pos][0] == "tag":
                node.tag = toks[pos][1]
                pos += 1
            return node
        raise ValueError(f"unexpected token {kind} {val}")

    root = parse_clade()
    while pos < len(toks) and toks[pos][0] == "tag":
        root.tag = toks[pos][1]
        pos += 1
    return root


def read_newick_file(path, annotated=False):
    with open(path) as fh:
        s = "".join(l for l in fh if l.strip())
    # drop leading "ntaxa ntree" header line
    s = re.sub(r"^\s*\d+\s+\d+\s*", "", s)
    return parse_newick(s, annotated=annotated)


def node_by_id(root, nid):
    for n in root.walk():
        if n.nid == nid:
            return n
    raise KeyError(nid)


def lca(nodes):
    if not nodes:
        return None
    paths = [n.path_nodes()[::-1] for n in nodes]
    last = paths[0][0]
    for level in zip(*paths):
        if all(x is level[0] for x in level):
            last = level[0]
        else:
            break
    return last


def mrca_by_tips(root, tip_names):
    tips = {t.name: t for t in root.tips()}
    return lca([tips[t] for t in tip_names])
