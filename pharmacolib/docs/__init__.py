"""Deterministic docsify site generation from the knowledge base.

build.py      one drug → a markdown tree (no LLM, no network, byte-identical on unchanged input)
build_set.py  the same for every drug in a source set, sharing the site's index/sidebar
"""
