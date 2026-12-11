#!/usr/bin/env python3
"""
generate_viewer.py - Generate the OKF viewer (okf-visor.html) from an OKF bundle.

Usage:
    python3 generate_viewer.py okf okf-visor.html

- Reads every .md in the bundle, parses the YAML frontmatter (including prefixed
  keys dc:/schema:/bioschemas:/ontology:) and the markdown body.
- Builds the graph: nodes (one .md = one node) and edges (markdown links to .md).
- Injects the data into a self-contained HTML template (no dependencies, offline).

Security: only reads the bundle's text files and writes a local HTML file. It does
not access the network or execute the bundle content. The template is embedded
(base64); nothing is downloaded.
"""
from __future__ import annotations
import base64, json, re, sys
from pathlib import Path

# Reserved files get a normalized, capitalized type so they sort and read like the
# rest of the OKF type vocabulary.
RESERVED_TYPE = {"index.md": "Index", "log.md": "Log"}
LINK_RE = re.compile(r"\[[^\]]*\]\(([^)]+)\)")
FM_RE = re.compile(r"^([A-Za-z0-9_:.\-]+):\s*(.*)$")

COLORS = {
    "Dataset": "#2A6F97", "Pipeline": "#2E7D5B", "Analysis": "#B5651D",
    "CellIdentity": "#7D4CDB", "OpenQuestion": "#C0392B", "Metric": "#0E8A8A",
    "Index": "#9AA3AD", "Log": "#9AA3AD",
}

# Node ordering in the viewer.
#
# Generic by design: the order follows the TYPE of each node, from the input data
# to the open questions, and alphabetically within each type. It must NOT name
# specific nodes of any one project.
#
# (Until 2026-08-12 this was a hardcoded list of the nodes of the first project
# that used OKF, alveolar-grn-mice-organoids. Any other bundle fell entirely into
# the "unknown" bucket and lost its ordering.)
TYPE_ORDER = [
    "Index", "Dataset", "Pipeline", "Analysis",
    "CellIdentity", "Metric", "OpenQuestion", "Log",
]

# Optional per-project override: if the bundle has okf/_flow_order.txt with one
# node id per line (e.g. "pipelines/qc-y-recorte"), that order wins.
FLOW_ORDER_FILE = "_flow_order.txt"

HEAD_B64 = (
    "PCFET0NUWVBFIGh0bWw+CjxodG1sIGxhbmc9ImVuIj4KPGhlYWQ+CjxtZXRhIGNoYXJzZXQ9InV0Zi04Ij4KPG1ldGEgbmFtZT0i"
    "dmlld3BvcnQiIGNvbnRlbnQ9IndpZHRoPWRldmljZS13aWR0aCwgaW5pdGlhbC1zY2FsZT0xIj4KPHRpdGxlPkFsdmVvbGFyIEdS"
    "TiDigJQgT0tGIHZpZXdlcjwvdGl0bGU+CjxzdHlsZT4KICA6cm9vdHsKICAgIC0tcGFwZXI6I0Y2RjhGQTsgLS1wYW5lbDojRkZG"
    "RkZGOyAtLWluazojMTYyMDJDOyAtLW11dGVkOiM1QjY2NzI7CiAgICAtLWxpbmU6I0UyRTdFQzsgLS1hY2NlbnQ6IzBFN0M4Njsg"
    "LS1hY2NlbnQtc29mdDojMGU3Yzg2MWE7CiAgICAtLW1vbm86dWktbW9ub3NwYWNlLFNGTW9uby1SZWd1bGFyLCJTRiBNb25vIixN"
    "ZW5sbyxDb25zb2xhcyxtb25vc3BhY2U7CiAgICAtLXNhbnM6dWktc2Fucy1zZXJpZiwtYXBwbGUtc3lzdGVtLCJTZWdvZSBVSSIs"
    "Um9ib3RvLEhlbHZldGljYSxBcmlhbCxzYW5zLXNlcmlmOwogICAgLS1kZXRhaWwtdzozODBweDsgLS1zaGVldC1oOjgydmg7CiAg"
    "fQogICp7Ym94LXNpemluZzpib3JkZXItYm94fQogIGh0bWwsYm9keXttYXJnaW46MDtoZWlnaHQ6MTAwJX0KICBib2R5e2ZvbnQt"
    "ZmFtaWx5OnZhcigtLXNhbnMpO2NvbG9yOnZhcigtLWluayk7YmFja2dyb3VuZDp2YXIoLS1wYXBlcil9CiAgaGVhZGVyewogICAg"
    "ZGlzcGxheTpmbGV4O2FsaWduLWl0ZW1zOmJhc2VsaW5lO2dhcDoxNHB4O2ZsZXgtd3JhcDp3cmFwOwogICAgcGFkZGluZzoxNHB4"
    "IDIwcHg7Ym9yZGVyLWJvdHRvbToxcHggc29saWQgdmFyKC0tbGluZSk7YmFja2dyb3VuZDp2YXIoLS1wYW5lbCkKICB9CiAgaGVh"
    "ZGVyIGgxe2ZvbnQtc2l6ZToxOHB4O21hcmdpbjowO2xldHRlci1zcGFjaW5nOi0uMDFlbX0KICAuYmFkZ2V7Zm9udC1mYW1pbHk6"
    "dmFyKC0tbW9ubyk7Zm9udC1zaXplOjExcHg7Y29sb3I6dmFyKC0tYWNjZW50KTsKICAgIGJvcmRlcjoxcHggc29saWQgdmFyKC0t"
    "YWNjZW50KTtib3JkZXItcmFkaXVzOjk5OXB4O3BhZGRpbmc6MnB4IDlweH0KICBoZWFkZXIgLm1ldGF7Zm9udC1mYW1pbHk6dmFy"
    "KC0tbW9ubyk7Zm9udC1zaXplOjEycHg7Y29sb3I6dmFyKC0tbXV0ZWQpO21hcmdpbi1sZWZ0OmF1dG99CiAgLndyYXB7ZGlzcGxh"
    "eTpncmlkO2dyaWQtdGVtcGxhdGUtY29sdW1uczoyNDBweCAxZnIgMDtoZWlnaHQ6Y2FsYygxMDAlIC0gNTNweCl9CiAgLndyYXAu"
    "ZGV0YWlsLW9wZW57Z3JpZC10ZW1wbGF0ZS1jb2x1bW5zOjI0MHB4IDFmciB2YXIoLS1kZXRhaWwtdyl9CiAgLyogcmFpbCAqLwog"
    "IC5yYWlse2JvcmRlci1yaWdodDoxcHggc29saWQgdmFyKC0tbGluZSk7b3ZlcmZsb3c6YXV0bztiYWNrZ3JvdW5kOnZhcigtLXBh"
    "bmVsKTtwYWRkaW5nOjEwcHggMH0KICAucmFpbCBoMntmb250LWZhbWlseTp2YXIoLS1tb25vKTtmb250LXNpemU6MTFweDt0ZXh0"
    "LXRyYW5zZm9ybTp1cHBlcmNhc2U7CiAgICBsZXR0ZXItc3BhY2luZzouMDhlbTtjb2xvcjp2YXIoLS1tdXRlZCk7bWFyZ2luOjE0"
    "cHggMTZweCA2cHh9CiAgLnJhaWwgYnV0dG9ue2Rpc3BsYXk6ZmxleDtnYXA6OXB4O2FsaWduLWl0ZW1zOmNlbnRlcjt3aWR0aDox"
    "MDAlO2JvcmRlcjowO2JhY2tncm91bmQ6bm9uZTsKICAgIHRleHQtYWxpZ246bGVmdDtwYWRkaW5nOjdweCAxNnB4O2ZvbnQtc2l6"
    "ZToxM3B4O2NvbG9yOnZhcigtLWluayk7Y3Vyc29yOnBvaW50ZXI7Zm9udC1mYW1pbHk6dmFyKC0tc2Fucyl9CiAgLnJhaWwgYnV0"
    "dG9uOmhvdmVyLC5yYWlsIGJ1dHRvbjpmb2N1cy12aXNpYmxle2JhY2tncm91bmQ6dmFyKC0tYWNjZW50LXNvZnQpO291dGxpbmU6"
    "bm9uZX0KICAucmFpbCBidXR0b24uYWN0aXZle2JhY2tncm91bmQ6dmFyKC0tYWNjZW50LXNvZnQpO2JveC1zaGFkb3c6aW5zZXQg"
    "M3B4IDAgMCB2YXIoLS1hY2NlbnQpfQogIC5kb3R7d2lkdGg6OXB4O2hlaWdodDo5cHg7Ym9yZGVyLXJhZGl1czo1MCU7ZmxleDow"
    "IDAgYXV0b30KICAvKiBncmFwaCAqLwogIC5zdGFnZXtwb3NpdGlvbjpyZWxhdGl2ZTtvdmVyZmxvdzpoaWRkZW59CiAgY2FudmFz"
    "e2Rpc3BsYXk6YmxvY2s7d2lkdGg6MTAwJTtoZWlnaHQ6MTAwJTt0b3VjaC1hY3Rpb246bm9uZX0KICAubGVnZW5ke3Bvc2l0aW9u"
    "OmFic29sdXRlO2xlZnQ6MTRweDtib3R0b206MTJweDtiYWNrZ3JvdW5kOnZhcigtLXBhbmVsKTsKICAgIGJvcmRlcjoxcHggc29s"
    "aWQgdmFyKC0tbGluZSk7Ym9yZGVyLXJhZGl1czoxMHB4O3BhZGRpbmc6OXB4IDEycHg7ZGlzcGxheTpmbGV4OwogICAgZmxleC13"
    "cmFwOndyYXA7Z2FwOjVweCAxNHB4O21heC13aWR0aDpjYWxjKDEwMCUgLSAyOHB4KTtib3gtc2hhZG93OjAgMXB4IDNweCAjMDAw"
    "MDAwMGR9CiAgLmxlZ2VuZCBzcGFue2ZvbnQtZmFtaWx5OnZhcigtLW1vbm8pO2ZvbnQtc2l6ZToxMXB4O2NvbG9yOnZhcigtLW11"
    "dGVkKTtkaXNwbGF5OmZsZXg7YWxpZ24taXRlbXM6Y2VudGVyO2dhcDo2cHh9CiAgLmhpbnR7cG9zaXRpb246YWJzb2x1dGU7cmln"
    "aHQ6MTRweDtib3R0b206MTJweDtmb250LWZhbWlseTp2YXIoLS1tb25vKTtmb250LXNpemU6MTFweDtjb2xvcjp2YXIoLS1tdXRl"
    "ZCl9CiAgLnJlbGF5b3V0e3Bvc2l0aW9uOmFic29sdXRlO3JpZ2h0OjE0cHg7dG9wOjEycHg7Zm9udC1mYW1pbHk6dmFyKC0tbW9u"
    "byk7Zm9udC1zaXplOjEycHg7Y29sb3I6dmFyKC0tYWNjZW50KTsKICAgIGJhY2tncm91bmQ6dmFyKC0tcGFuZWwpO2JvcmRlcjox"
    "cHggc29saWQgdmFyKC0tYWNjZW50KTtib3JkZXItcmFkaXVzOjhweDtwYWRkaW5nOjVweCAxMXB4O2N1cnNvcjpwb2ludGVyfQog"
    "IC5yZWxheW91dDpob3ZlciwucmVsYXlvdXQ6Zm9jdXMtdmlzaWJsZXtiYWNrZ3JvdW5kOnZhcigtLWFjY2VudC1zb2Z0KTtvdXRs"
    "aW5lOm5vbmV9CiAgLyogZGV0YWlsICovCiAgLmRldGFpbHtib3JkZXItbGVmdDoxcHggc29saWQgdmFyKC0tbGluZSk7YmFja2dy"
    "b3VuZDp2YXIoLS1wYW5lbCk7b3ZlcmZsb3c6aGlkZGVuO3BhZGRpbmc6MDtwb3NpdGlvbjpyZWxhdGl2ZX0KICAuZHNjcm9sbHto"
    "ZWlnaHQ6MTAwJTtvdmVyZmxvdzphdXRvfQogIC5yZXNpemVye3Bvc2l0aW9uOmFic29sdXRlO2xlZnQ6MDt0b3A6MDt3aWR0aDo5"
    "cHg7aGVpZ2h0OjEwMCU7Y3Vyc29yOmNvbC1yZXNpemU7ei1pbmRleDo2O3RvdWNoLWFjdGlvbjpub25lfQogIC5yZXNpemVyOjph"
    "ZnRlcntjb250ZW50OiIiO3Bvc2l0aW9uOmFic29sdXRlO2xlZnQ6M3B4O3RvcDo1MCU7dHJhbnNmb3JtOnRyYW5zbGF0ZVkoLTUw"
    "JSk7d2lkdGg6M3B4O2hlaWdodDo0NnB4O2JvcmRlci1yYWRpdXM6M3B4O2JhY2tncm91bmQ6dmFyKC0tbGluZSl9CiAgLnJlc2l6"
    "ZXI6aG92ZXI6OmFmdGVye2JhY2tncm91bmQ6dmFyKC0tYWNjZW50KX0KICAuZGV0YWlsIC5oZWFke3Bvc2l0aW9uOnN0aWNreTt0"
    "b3A6MDtiYWNrZ3JvdW5kOnZhcigtLXBhbmVsKTtib3JkZXItYm90dG9tOjFweCBzb2xpZCB2YXIoLS1saW5lKTsKICAgIHBhZGRp"
    "bmc6MTZweCAxOHB4IDEycHh9CiAgLmNoaXB7Zm9udC1mYW1pbHk6dmFyKC0tbW9ubyk7Zm9udC1zaXplOjExcHg7Y29sb3I6I2Zm"
    "Zjtib3JkZXItcmFkaXVzOjk5OXB4O3BhZGRpbmc6MnB4IDlweDtkaXNwbGF5OmlubGluZS1ibG9ja30KICAuZGV0YWlsIGgze21h"
    "cmdpbjoxMHB4IDAgNHB4O2ZvbnQtc2l6ZToxN3B4O2xldHRlci1zcGFjaW5nOi0uMDFlbX0KICAuZGV0YWlsIC5kZXNje2NvbG9y"
    "OnZhcigtLW11dGVkKTtmb250LXNpemU6MTNweDttYXJnaW46MH0KICAuZGV0YWlsIC5ib2R5e3BhZGRpbmc6MTRweCAxOHB4IDQw"
    "cHg7Zm9udC1zaXplOjEzLjVweDtsaW5lLWhlaWdodDoxLjZ9CiAgLmRldGFpbCAuYm9keSBoMSwuZGV0YWlsIC5ib2R5IGgyLC5k"
    "ZXRhaWwgLmJvZHkgaDN7bGV0dGVyLXNwYWNpbmc6LS4wMWVtO2xpbmUtaGVpZ2h0OjEuMjV9CiAgLmRldGFpbCAuYm9keSBoMXtm"
    "b250LXNpemU6MTZweDttYXJnaW46MThweCAwIDZweH0KICAuZGV0YWlsIC5ib2R5IGgye2ZvbnQtc2l6ZToxNHB4O21hcmdpbjox"
    "NnB4IDAgNnB4O2NvbG9yOnZhcigtLWluayl9CiAgLmRldGFpbCAuYm9keSBoM3tmb250LXNpemU6MTNweDttYXJnaW46MTRweCAw"
    "IDRweDtjb2xvcjp2YXIoLS1tdXRlZCk7Zm9udC1mYW1pbHk6dmFyKC0tbW9ubyk7dGV4dC10cmFuc2Zvcm06dXBwZXJjYXNlO2xl"
    "dHRlci1zcGFjaW5nOi4wNmVtfQogIC5kZXRhaWwgLmJvZHkgY29kZXtmb250LWZhbWlseTp2YXIoLS1tb25vKTtmb250LXNpemU6"
    "MTJweDtiYWNrZ3JvdW5kOiNlZWYxZjQ7cGFkZGluZzoxcHggNXB4O2JvcmRlci1yYWRpdXM6NXB4fQogIC5kZXRhaWwgLmJvZHkg"
    "cHJle2JhY2tncm91bmQ6IzBmMTcyMjtjb2xvcjojZGRlNmYwO3BhZGRpbmc6MTJweCAxNHB4O2JvcmRlci1yYWRpdXM6OXB4O292"
    "ZXJmbG93OmF1dG99CiAgLmRldGFpbCAuYm9keSBwcmUgY29kZXtiYWNrZ3JvdW5kOm5vbmU7Y29sb3I6aW5oZXJpdDtwYWRkaW5n"
    "OjB9CiAgLmRldGFpbCAuYm9keSB0YWJsZXtib3JkZXItY29sbGFwc2U6Y29sbGFwc2U7d2lkdGg6MTAwJTttYXJnaW46OHB4IDA7"
    "Zm9udC1zaXplOjEyLjVweH0KICAuZGV0YWlsIC5ib2R5IHRoLC5kZXRhaWwgLmJvZHkgdGR7Ym9yZGVyOjFweCBzb2xpZCB2YXIo"
    "LS1saW5lKTtwYWRkaW5nOjVweCA4cHg7dGV4dC1hbGlnbjpsZWZ0O3ZlcnRpY2FsLWFsaWduOnRvcH0KICAuZGV0YWlsIC5ib2R5"
    "IHRoe2JhY2tncm91bmQ6I2YwZjNmNjtmb250LXdlaWdodDo2MDB9CiAgLmRldGFpbCAuYm9keSBibG9ja3F1b3Rle21hcmdpbjo4"
    "cHggMDtwYWRkaW5nOjZweCAxMnB4O2JvcmRlci1sZWZ0OjNweCBzb2xpZCB2YXIoLS1hY2NlbnQpOwogICAgYmFja2dyb3VuZDp2"
    "YXIoLS1hY2NlbnQtc29mdCk7Y29sb3I6IzMxNDA1MDtib3JkZXItcmFkaXVzOjAgOHB4IDhweCAwfQogIC5kZXRhaWwgLmJvZHkg"
    "YXtjb2xvcjp2YXIoLS1hY2NlbnQpO3RleHQtZGVjb3JhdGlvbjpub25lO2JvcmRlci1ib3R0b206MXB4IHNvbGlkICMwZTdjODY1"
    "NX0KICAuZGV0YWlsIC5ib2R5IGE6aG92ZXJ7Ym9yZGVyLWJvdHRvbS1jb2xvcjp2YXIoLS1hY2NlbnQpfQogIC50b2Rve2JhY2tn"
    "cm91bmQ6I2ZmZjRlMDtib3JkZXItcmFkaXVzOjRweDtwYWRkaW5nOjAgM3B4O2NvbG9yOiM4YTU4MDA7Zm9udC13ZWlnaHQ6NjAw"
    "fQogIC5tZXRhd3JhcHttYXJnaW46MCAwIDE0cHg7Ym9yZGVyOjFweCBzb2xpZCB2YXIoLS1saW5lKTtib3JkZXItcmFkaXVzOjEw"
    "cHg7b3ZlcmZsb3c6aGlkZGVufQogIC5tZXRhaGVhZHtmb250LWZhbWlseTp2YXIoLS1tb25vKTtmb250LXNpemU6MTFweDt0ZXh0"
    "LXRyYW5zZm9ybTp1cHBlcmNhc2U7bGV0dGVyLXNwYWNpbmc6LjA2ZW07CiAgICBjb2xvcjp2YXIoLS1tdXRlZCk7YmFja2dyb3Vu"
    "ZDojZjBmM2Y2O3BhZGRpbmc6NnB4IDEycHg7Ym9yZGVyLWJvdHRvbToxcHggc29saWQgdmFyKC0tbGluZSl9CiAgLm1ldGFyb3d7"
    "ZGlzcGxheTpncmlkO2dyaWQtdGVtcGxhdGUtY29sdW1uczoxMThweCAxZnI7Z2FwOjEwcHg7cGFkZGluZzo2cHggMTJweDtmb250"
    "LXNpemU6MTIuNXB4O2JvcmRlci10b3A6MXB4IHNvbGlkICNlZWYxZjR9CiAgLm1ldGFyb3c6Zmlyc3Qtb2YtdHlwZXtib3JkZXIt"
    "dG9wOjB9CiAgLm1ldGFre2NvbG9yOnZhcigtLW11dGVkKX0KICAubWV0YXZ7Y29sb3I6dmFyKC0taW5rKTt3b3JkLWJyZWFrOmJy"
    "ZWFrLXdvcmR9CiAgLm1ldGF2IGF7Y29sb3I6dmFyKC0tYWNjZW50KTt0ZXh0LWRlY29yYXRpb246bm9uZTtib3JkZXItYm90dG9t"
    "OjFweCBzb2xpZCAjMGU3Yzg2NTV9CiAgLmt3e2Rpc3BsYXk6aW5saW5lLWJsb2NrO2ZvbnQtZmFtaWx5OnZhcigtLW1vbm8pO2Zv"
    "bnQtc2l6ZToxMXB4O2JhY2tncm91bmQ6dmFyKC0tYWNjZW50LXNvZnQpOwogICAgY29sb3I6dmFyKC0tYWNjZW50KTtib3JkZXIt"
    "cmFkaXVzOjk5OXB4O3BhZGRpbmc6MXB4IDhweDttYXJnaW46MXB4IDJweH0KICAuY3VyaWV7ZGlzcGxheTppbmxpbmUtYmxvY2s7"
    "Zm9udC1mYW1pbHk6dmFyKC0tbW9ubyk7Zm9udC1zaXplOjExcHg7YmFja2dyb3VuZDojZWVmNGZmO2NvbG9yOiMyYTRkOGY7CiAg"
    "ICBib3JkZXI6MXB4IHNvbGlkICNkNGUwZjU7Ym9yZGVyLXJhZGl1czo2cHg7cGFkZGluZzoxcHggN3B4O21hcmdpbjoxcHggMnB4"
    "O3RleHQtZGVjb3JhdGlvbjpub25lfQogIC5jdXJpZTpob3ZlcntiYWNrZ3JvdW5kOiNlMmVjZmZ9CiAgLmNsb3Nle3Bvc2l0aW9u"
    "OmFic29sdXRlO3JpZ2h0OjEycHg7dG9wOjEycHg7ei1pbmRleDo3O2JvcmRlcjoxcHggc29saWQgdmFyKC0tbGluZSk7YmFja2dy"
    "b3VuZDp2YXIoLS1wYW5lbCk7CiAgICBib3JkZXItcmFkaXVzOjhweDt3aWR0aDozMHB4O2hlaWdodDozMHB4O2N1cnNvcjpwb2lu"
    "dGVyO2ZvbnQtc2l6ZToxNnB4O2NvbG9yOnZhcigtLW11dGVkKX0KICAuY2xvc2U6aG92ZXJ7Y29sb3I6dmFyKC0taW5rKX0KICBA"
    "bWVkaWEgKG1heC13aWR0aDo4NjBweCl7CiAgICAud3JhcCwud3JhcC5kZXRhaWwtb3BlbntncmlkLXRlbXBsYXRlLWNvbHVtbnM6"
    "MWZyO2dyaWQtdGVtcGxhdGUtcm93czphdXRvIDU2dmh9CiAgICAucmFpbHtkaXNwbGF5OmZsZXg7b3ZlcmZsb3cteDphdXRvO2Jv"
    "cmRlci1yaWdodDowO2JvcmRlci1ib3R0b206MXB4IHNvbGlkIHZhcigtLWxpbmUpO3BhZGRpbmc6NnB4fQogICAgLnJhaWwgaDJ7"
    "ZGlzcGxheTpub25lfQogICAgLnJhaWwgYnV0dG9ue3dpZHRoOmF1dG87d2hpdGUtc3BhY2U6bm93cmFwO2JvcmRlcjoxcHggc29s"
    "aWQgdmFyKC0tbGluZSk7Ym9yZGVyLXJhZGl1czo5OTlweDttYXJnaW46M3B4fQogICAgLnJhaWwgYnV0dG9uLmFjdGl2ZXtib3gt"
    "c2hhZG93Om5vbmU7Ym9yZGVyLWNvbG9yOnZhcigtLWFjY2VudCl9CiAgICAuZGV0YWlse3Bvc2l0aW9uOmZpeGVkO2luc2V0OmF1"
    "dG8gMCAwIDA7aGVpZ2h0OnZhcigtLXNoZWV0LWgpO21heC1oZWlnaHQ6OTZ2aDtib3JkZXItbGVmdDowO2JvcmRlci10b3A6MXB4"
    "IHNvbGlkIHZhcigtLWxpbmUpOwogICAgICBib3JkZXItcmFkaXVzOjE0cHggMTRweCAwIDA7Ym94LXNoYWRvdzowIC02cHggMjRw"
    "eCAjMDAwMzt0cmFuc2Zvcm06dHJhbnNsYXRlWSgxMDElKTt0cmFuc2l0aW9uOnRyYW5zZm9ybSAuMjVzfQogICAgLndyYXAuZGV0"
    "YWlsLW9wZW4gLmRldGFpbHt0cmFuc2Zvcm06dHJhbnNsYXRlWSgwKX0KICAgIC53cmFwLmRldGFpbC1vcGVue2dyaWQtdGVtcGxh"
    "dGUtY29sdW1uczoxZnJ9CiAgICAucmVzaXplcntsZWZ0OjA7cmlnaHQ6MDt0b3A6MDt3aWR0aDphdXRvO2hlaWdodDoyMnB4O2N1"
    "cnNvcjpyb3ctcmVzaXplfQogICAgLnJlc2l6ZXI6OmFmdGVye2xlZnQ6NTAlO3RvcDo4cHg7dHJhbnNmb3JtOnRyYW5zbGF0ZVgo"
    "LTUwJSk7d2lkdGg6NDZweDtoZWlnaHQ6NXB4fQogICAgLmRzY3JvbGx7cGFkZGluZy10b3A6MTZweH0KICB9CiAgQG1lZGlhIChw"
    "cmVmZXJzLXJlZHVjZWQtbW90aW9uOnJlZHVjZSl7LmRldGFpbHt0cmFuc2l0aW9uOm5vbmV9fQo8L3N0eWxlPgo8L2hlYWQ+Cjxi"
    "b2R5Pgo8aGVhZGVyPgogIDxoMT5BbHZlb2xhciBHUk4g4oCUIE1vdXNlIG9yZ2Fub2lkczwvaDE+CiAgPHNwYW4gY2xhc3M9ImJh"
    "ZGdlIj5PS0YgdjAuMTwvc3Bhbj4KICA8c3BhbiBjbGFzcz0ibWV0YSIgaWQ9Im1ldGEiPjwvc3Bhbj4KPC9oZWFkZXI+CjxkaXYg"
    "Y2xhc3M9IndyYXAiIGlkPSJ3cmFwIj4KICA8bmF2IGNsYXNzPSJyYWlsIiBpZD0icmFpbCI+PC9uYXY+CiAgPGRpdiBjbGFzcz0i"
    "c3RhZ2UiPgogICAgPGNhbnZhcyBpZD0iY3YiPjwvY2FudmFzPgogICAgPGRpdiBjbGFzcz0ibGVnZW5kIiBpZD0ibGVnZW5kIj48"
    "L2Rpdj4KICAgIDxidXR0b24gY2xhc3M9InJlbGF5b3V0IiBpZD0icmVsYXlvdXQiPlJlLWxheW91dDwvYnV0dG9uPgogICAgPGRp"
    "diBjbGFzcz0iaGludCI+ZHJhZyBub2RlcyDCtyBjbGljayB0byBvcGVuPC9kaXY+CiAgPC9kaXY+CiAgPGFzaWRlIGNsYXNzPSJk"
    "ZXRhaWwiIGlkPSJkZXRhaWwiPjwvYXNpZGU+CjwvZGl2Pgo8c2NyaXB0Pg=="
)
TAIL_B64 = (
    "Y29uc3QgQyA9IERBVEEuY29sb3JzOwpjb25zdCBjb2xvck9mID0gdCA9PiBPYmplY3QucHJvdG90eXBlLmhhc093blByb3BlcnR5"
    "LmNhbGwoQyx0KSA/IENbdF0gOiAiIzlBQTNBRCI7CgovKiAtLS0tLS0tLS0tIG1hcmtkb3duIG3DrW5pbW8gKGVzY2FwYWRvIHBy"
    "aW1lcm8pIC0tLS0tLS0tLS0gKi8KZnVuY3Rpb24gZXNjKHMpe3JldHVybiBTdHJpbmcocykucmVwbGFjZSgvJi9nLCImYW1wOyIp"
    "LnJlcGxhY2UoLzwvZywiJmx0OyIpLnJlcGxhY2UoLz4vZywiJmd0OyIpLnJlcGxhY2UoLyIvZywiJnF1b3Q7IikucmVwbGFjZSgv"
    "Jy9nLCImIzM5OyIpO30KLyogaHJlZjogc29sbyBodHRwKHMpIG8gcnV0YXMgcmVsYXRpdmFzOyBjdWFscXVpZXIgb3RybyBlc3F1"
    "ZW1hIChqYXZhc2NyaXB0OiwgZGF0YTouLi4pIHNlIGRlc2NhcnRhICovCmZ1bmN0aW9uIHNhZmVIcmVmKHUpeyBjb25zdCBzPVN0"
    "cmluZyh1KS5yZXBsYWNlKC9bXHgwMC1ceDIwXS9nLCIiKTsKICBpZigvXmh0dHBzPzpcL1wvL2kudGVzdChzKSkgcmV0dXJuIHU7"
    "CiAgcmV0dXJuIC9eW15cLz8jXSo6Ly50ZXN0KHMpID8gbnVsbCA6IHU7IH0KZnVuY3Rpb24gbm9ybUlkKGJhc2UsIGxpbmspewog"
    "IGxldCBwYXJ0cyA9IChiYXNlID8gYmFzZS5zcGxpdCgiLyIpIDogW10pOwogIGZvcihjb25zdCBzZWcgb2YgbGluay5zcGxpdCgi"
    "LyIpKXsKICAgIGlmKHNlZz09PSIifHxzZWc9PT0iLiIpIGNvbnRpbnVlOwogICAgaWYoc2VnPT09Ii4uIikgcGFydHMucG9wKCk7"
    "IGVsc2UgcGFydHMucHVzaChzZWcpOwogIH0KICByZXR1cm4gcGFydHMuam9pbigiLyIpOwp9CmZ1bmN0aW9uIGlubGluZShzLCBi"
    "YXNlKXsKICBzID0gcy5yZXBsYWNlKC9gKFteYF0rKWAvZywgKG0sYyk9PiI8Y29kZT4iK2MrIjwvY29kZT4iKTsKICBzID0gcy5y"
    "ZXBsYWNlKC9cKlwqKFteKl0rKVwqXCovZywgIjxzdHJvbmc+JDE8L3N0cm9uZz4iKTsKICBzID0gcy5yZXBsYWNlKC9cWyhbXlxd"
    "XSspXF1cKChbXildKylcKS9nLCAobSx0eHQsdXJsKT0+ewogICAgaWYodXJsLmVuZHNXaXRoKCIubWQiKSl7CiAgICAgIGNvbnN0"
    "IHRpZCA9IG5vcm1JZChiYXNlLCB1cmwucmVwbGFjZSgvXC5tZCQvLCIiKSk7CiAgICAgIHJldHVybiBgPGEgaHJlZj0iIyIgZGF0"
    "YS1uYXY9IiR7dGlkfSI+JHt0eHR9PC9hPmA7CiAgICB9CiAgICBpZihzYWZlSHJlZih1cmwpPT09bnVsbCkgcmV0dXJuIHR4dDsK"
    "ICAgIHJldHVybiBgPGEgaHJlZj0iJHt1cmx9IiB0YXJnZXQ9Il9ibGFuayIgcmVsPSJub29wZW5lciI+JHt0eHR9PC9hPmA7CiAg"
    "fSk7CiAgcyA9IHMucmVwbGFjZSgvXFsoUE9SIENPTkZJUk1BUnxUTyBDT05GSVJNKShbXlxdXSopXF0vZywgJzxzcGFuIGNsYXNz"
    "PSJ0b2RvIj5bJDEkMl08L3NwYW4+Jyk7CiAgcmV0dXJuIHM7Cn0KZnVuY3Rpb24gbWRUb0h0bWwoc3JjLCBiYXNlKXsKICBjb25z"
    "dCBsaW5lcyA9IGVzYyhzcmMpLnNwbGl0KCJcbiIpOwogIGxldCBodG1sPSIiLCBpPTA7CiAgd2hpbGUoaTxsaW5lcy5sZW5ndGgp"
    "ewogICAgbGV0IGxuID0gbGluZXNbaV07CiAgICBpZigvXmBgYC8udGVzdChsbikpeyBsZXQgYnVmPVtdOyBpKys7IHdoaWxlKGk8"
    "bGluZXMubGVuZ3RoICYmICEvXmBgYC8udGVzdChsaW5lc1tpXSkpe2J1Zi5wdXNoKGxpbmVzW2ldKTtpKys7fSBpKys7CiAgICAg"
    "IGh0bWwrPSI8cHJlPjxjb2RlPiIrYnVmLmpvaW4oIlxuIikrIjwvY29kZT48L3ByZT4iOyBjb250aW51ZTsgfQogICAgbGV0IGgg"
    "PSBsbi5tYXRjaCgvXigjezEsM30pXHMrKC4qKSQvKTsKICAgIGlmKGgpeyBjb25zdCBsdmw9aFsxXS5sZW5ndGg7IGh0bWwrPWA8"
    "aCR7bHZsfT5gK2lubGluZShoWzJdLGJhc2UpK2A8L2gke2x2bH0+YDsgaSsrOyBjb250aW51ZTsgfQogICAgaWYoL14+XHM/Ly50"
    "ZXN0KGxuKSl7IGxldCBidWY9W107IHdoaWxlKGk8bGluZXMubGVuZ3RoICYmIC9ePlxzPy8udGVzdChsaW5lc1tpXSkpe2J1Zi5w"
    "dXNoKGxpbmVzW2ldLnJlcGxhY2UoL14+XHM/LywiIikpO2krKzt9CiAgICAgIGh0bWwrPSI8YmxvY2txdW90ZT4iK2lubGluZShi"
    "dWYuam9pbigiICIpLGJhc2UpKyI8L2Jsb2NrcXVvdGU+IjsgY29udGludWU7IH0KICAgIGlmKC9eXHwuKlx8Ly50ZXN0KGxuKSl7"
    "IGxldCByb3dzPVtdOyB3aGlsZShpPGxpbmVzLmxlbmd0aCAmJiAvXlx8LipcfC8udGVzdChsaW5lc1tpXSkpe3Jvd3MucHVzaChs"
    "aW5lc1tpXSk7aSsrO30KICAgICAgY29uc3QgY2VsbHM9cj0+ci5zcGxpdCgifCIpLnNsaWNlKDEsLTEpLm1hcChjPT5jLnRyaW0o"
    "KSk7CiAgICAgIGxldCB0PSI8dGFibGU+Ijsgcm93cy5mb3JFYWNoKChyLHJpKT0+eyBpZigvXlx8W1xzOnwtXStcfCQvLnRlc3Qo"
    "cikpcmV0dXJuOwogICAgICAgIGNvbnN0IHRhZyA9IHJpPT09MD8idGgiOiJ0ZCI7IHQrPSI8dHI+IitjZWxscyhyKS5tYXAoYz0+"
    "YDwke3RhZ30+YCtpbmxpbmUoYyxiYXNlKStgPC8ke3RhZ30+YCkuam9pbigiIikrIjwvdHI+IjsgfSk7CiAgICAgIGh0bWwrPXQr"
    "IjwvdGFibGU+IjsgY29udGludWU7IH0KICAgIGlmKC9eWy0qXVxzKy8udGVzdChsbikpeyBsZXQgYnVmPVtdOyB3aGlsZShpPGxp"
    "bmVzLmxlbmd0aCAmJiAvXlstKl1ccysvLnRlc3QobGluZXNbaV0pKXtidWYucHVzaChsaW5lc1tpXS5yZXBsYWNlKC9eWy0qXVxz"
    "Ky8sIiIpKTtpKys7fQogICAgICBodG1sKz0iPHVsPiIrYnVmLm1hcChiPT4iPGxpPiIraW5saW5lKGIsYmFzZSkrIjwvbGk+Iiku"
    "am9pbigiIikrIjwvdWw+IjsgY29udGludWU7IH0KICAgIGlmKC9eXGQrXC5ccysvLnRlc3QobG4pKXsgbGV0IGJ1Zj1bXTsgd2hp"
    "bGUoaTxsaW5lcy5sZW5ndGggJiYgL15cZCtcLlxzKy8udGVzdChsaW5lc1tpXSkpe2J1Zi5wdXNoKGxpbmVzW2ldLnJlcGxhY2Uo"
    "L15cZCtcLlxzKy8sIiIpKTtpKys7fQogICAgICBodG1sKz0iPG9sPiIrYnVmLm1hcChiPT4iPGxpPiIraW5saW5lKGIsYmFzZSkr"
    "IjwvbGk+Iikuam9pbigiIikrIjwvb2w+IjsgY29udGludWU7IH0KICAgIGlmKGxuLnRyaW0oKT09PSIiKXsgaSsrOyBjb250aW51"
    "ZTsgfQogICAgbGV0IGJ1Zj1bXTsgd2hpbGUoaTxsaW5lcy5sZW5ndGggJiYgbGluZXNbaV0udHJpbSgpIT09IiIgJiYgIS9eKCN7"
    "MSwzfVxzfD58XHx8Wy0qXVxzfFxkK1wuXHN8YGBgKS8udGVzdChsaW5lc1tpXSkpe2J1Zi5wdXNoKGxpbmVzW2ldKTtpKys7fQog"
    "ICAgaHRtbCs9IjxwPiIraW5saW5lKGJ1Zi5qb2luKCIgIiksYmFzZSkrIjwvcD4iOwogIH0KICByZXR1cm4gaHRtbDsKfQoKLyog"
    "LS0tLS0tLS0tLSBlc3RhZG8gLyBsYXlvdXQgLS0tLS0tLS0tLSAqLwpjb25zdCBjdj1kb2N1bWVudC5nZXRFbGVtZW50QnlJZCgi"
    "Y3YiKSwgY3R4PWN2LmdldENvbnRleHQoIjJkIik7CmNvbnN0IE49REFUQS5ub2RlcywgRT1EQVRBLmVkZ2VzOwpjb25zdCBpZHg9"
    "T2JqZWN0LmZyb21FbnRyaWVzKE4ubWFwKChuLGkpPT5bbi5pZCxpXSkpOwpjb25zdCBkZWc9T2JqZWN0LmZyb21FbnRyaWVzKE4u"
    "bWFwKG49PltuLmlkLDBdKSk7CkUuZm9yRWFjaChlPT57ZGVnW2Uuc291cmNlXSsrO2RlZ1tlLnRhcmdldF0rKzt9KTsKbGV0IFc9"
    "MCxIPTAsZHByPU1hdGgubWF4KDEsd2luZG93LmRldmljZVBpeGVsUmF0aW98fDEpOwpsZXQgc2VsPW51bGwsIGhvdmVyPW51bGws"
    "IGRyYWdJZD1udWxsLCBtb3ZlZD1mYWxzZSwgc3RhcnRYPTAsIHN0YXJ0WT0wLCByYWY9bnVsbCwgZnJhbWVzPTA7CmNvbnN0IHJv"
    "b3Q9ZG9jdW1lbnQuZG9jdW1lbnRFbGVtZW50LCBzaGVldE1RPW1hdGNoTWVkaWEoIihtYXgtd2lkdGg6ODYwcHgpIik7CmZ1bmN0"
    "aW9uIGF0dGFjaFJlc2l6ZXIoZCl7IGNvbnN0IHI9ZC5xdWVyeVNlbGVjdG9yKCIucmVzaXplciIpOyBpZighcikgcmV0dXJuOwog"
    "IHIuYWRkRXZlbnRMaXN0ZW5lcigicG9pbnRlcmRvd24iLGV2PT57IGV2LnByZXZlbnREZWZhdWx0KCk7IHIuc2V0UG9pbnRlckNh"
    "cHR1cmUoZXYucG9pbnRlcklkKTsKICAgIGNvbnN0IG1vdmU9ZT0+eyBpZihzaGVldE1RLm1hdGNoZXMpeyBsZXQgaD13aW5kb3cu"
    "aW5uZXJIZWlnaHQtZS5jbGllbnRZOwogICAgICAgIGg9TWF0aC5tYXgod2luZG93LmlubmVySGVpZ2h0KjAuMyxNYXRoLm1pbih3"
    "aW5kb3cuaW5uZXJIZWlnaHQqMC45NixoKSk7IHJvb3Quc3R5bGUuc2V0UHJvcGVydHkoIi0tc2hlZXQtaCIsaCsicHgiKTsgfQog"
    "ICAgICBlbHNlIHsgbGV0IHc9d2luZG93LmlubmVyV2lkdGgtZS5jbGllbnRYOyB3PU1hdGgubWF4KDMwMCxNYXRoLm1pbih3aW5k"
    "b3cuaW5uZXJXaWR0aC0zNjAsdykpOwogICAgICAgIHJvb3Quc3R5bGUuc2V0UHJvcGVydHkoIi0tZGV0YWlsLXciLHcrInB4Iik7"
    "IHJlc2l6ZSgpOyB9IH07CiAgICBjb25zdCB1cD0oKT0+eyByLnJlbW92ZUV2ZW50TGlzdGVuZXIoInBvaW50ZXJtb3ZlIixtb3Zl"
    "KTsgd2luZG93LnJlbW92ZUV2ZW50TGlzdGVuZXIoInBvaW50ZXJ1cCIsdXApOyB9OwogICAgci5hZGRFdmVudExpc3RlbmVyKCJw"
    "b2ludGVybW92ZSIsbW92ZSk7IHdpbmRvdy5hZGRFdmVudExpc3RlbmVyKCJwb2ludGVydXAiLHVwKTsgfSk7IH0KCk4uZm9yRWFj"
    "aCgobixrKT0+eyBjb25zdCBhPTIqTWF0aC5QSSprL04ubGVuZ3RoOyBuLng9TWF0aC5jb3MoYSkqMTIwOyBuLnk9TWF0aC5zaW4o"
    "YSkqMTIwOyBuLnZ4PTA7IG4udnk9MDsgfSk7CmNvbnN0IF9peGk9aWR4WyJpbmRleCJdOyBpZihfaXhpIT1udWxsKXsgTltfaXhp"
    "XS54PTA7IE5bX2l4aV0ueT0wOyBOW19peGldLnZ4PTA7IE5bX2l4aV0udnk9MDsgTltfaXhpXS5maXhlZD10cnVlOyB9CgpmdW5j"
    "dGlvbiByZXNpemUoKXsgY29uc3Qgcj1jdi5wYXJlbnRFbGVtZW50LmdldEJvdW5kaW5nQ2xpZW50UmVjdCgpOyBXPXIud2lkdGg7"
    "SD1yLmhlaWdodDsKICBjdi53aWR0aD1XKmRwcjtjdi5oZWlnaHQ9SCpkcHI7Y3R4LnNldFRyYW5zZm9ybShkcHIsMCwwLGRwciww"
    "LDApOyB9CmZ1bmN0aW9uIHJhZGl1cyhuKXsgcmV0dXJuIDkrTWF0aC5taW4oOCxkZWdbbi5pZF0qMi4yKTsgfQoKY29uc3QgcmVk"
    "dWNlPW1hdGNoTWVkaWEoIihwcmVmZXJzLXJlZHVjZWQtbW90aW9uOnJlZHVjZSkiKS5tYXRjaGVzOwpmdW5jdGlvbiB0aWNrKCl7"
    "CiAgLy8gcmVwdWxzacOzbiBlbnRyZSBub2RvcyAoZnVlcnphIGFjb3RhZGEgcGFyYSBldml0YXIgaW5lc3RhYmlsaWRhZCkKICBm"
    "b3IobGV0IGk9MDtpPE4ubGVuZ3RoO2krKyl7IGNvbnN0IGE9TltpXTsKICAgIGZvcihsZXQgaj1pKzE7ajxOLmxlbmd0aDtqKysp"
    "eyBjb25zdCBiPU5bal07CiAgICAgIGxldCBkeD1hLngtYi54LCBkeT1hLnktYi55LCBkMj1keCpkeCtkeSpkeTsgaWYoZDI8MSlk"
    "Mj0xOwogICAgICBsZXQgZD1NYXRoLnNxcnQoZDIpLCBmPU1hdGgubWluKDQyMDAvZDIsNDUpLCB1eD1keC9kLCB1eT1keS9kOwog"
    "ICAgICBhLnZ4Kz11eCpmOyBhLnZ5Kz11eSpmOyBiLnZ4LT11eCpmOyBiLnZ5LT11eSpmOyB9IH0KICAvLyByZXNvcnRlcyBhIGxv"
    "IGxhcmdvIGRlIGxhcyBhcmlzdGFzCiAgY29uc3QgTD0xMzAsIGtzPTAuMDM7CiAgRS5mb3JFYWNoKGU9PnsgY29uc3QgYT1OW2lk"
    "eFtlLnNvdXJjZV1dLCBiPU5baWR4W2UudGFyZ2V0XV07CiAgICBsZXQgZHg9Yi54LWEueCwgZHk9Yi55LWEueSwgZD1NYXRoLnNx"
    "cnQoZHgqZHgrZHkqZHkpfHwxLCBmPShkLUwpKmtzLCB1eD1keC9kLCB1eT1keS9kOwogICAgYS52eCs9dXgqZjsgYS52eSs9dXkq"
    "ZjsgYi52eC09dXgqZjsgYi52eS09dXkqZjsgfSk7CiAgLy8gY2VudHJhZG8gaGFjaWEgZWwgb3JpZ2VuICsgaW50ZWdyYWNpw7Nu"
    "ICsgbMOtbWl0ZXMgZW4gcGFudGFsbGEKICBjb25zdCBsaW0gPSBNYXRoLm1heCgxMjAsIE1hdGgubWluKFcsSCkvMiAtIDYwKTsK"
    "ICBOLmZvckVhY2gobj0+eyBpZihuLmZpeGVkKXsgbi52eD0wOyBuLnZ5PTA7IHJldHVybjsgfQogICAgbi52eCs9LW4ueCowLjAx"
    "OyBuLnZ5Kz0tbi55KjAuMDE7CiAgICBuLnZ4Kj0wLjg1OyBuLnZ5Kj0wLjg1OyBuLngrPW4udng7IG4ueSs9bi52eTsKICAgIGlm"
    "KG4ueD4gbGltKXtuLng9IGxpbTtuLnZ4Kj0tMC41O30gaWYobi54PC1saW0pe24ueD0tbGltO24udngqPS0wLjU7fQogICAgaWYo"
    "bi55PiBsaW0pe24ueT0gbGltO24udnkqPS0wLjU7fSBpZihuLnk8LWxpbSl7bi55PS1saW07bi52eSo9LTAuNTt9IH0pOwp9CmZ1"
    "bmN0aW9uIGRyYXcoKXsKICBjdHguY2xlYXJSZWN0KDAsMCxXLEgpOwogIGNvbnN0IGN4PVcvMiwgY3k9SC8yOwogIC8vIGRpc2gg"
    "YmFja2Ryb3AKICBjdHguc3Ryb2tlU3R5bGU9IiNlOWVkZjEiOwogIGZvcihsZXQgcj04MDtyPE1hdGgubWF4KFcsSCk7cis9ODAp"
    "eyBjdHguYmVnaW5QYXRoKCk7Y3R4LmFyYyhjeCxjeSxyLDAsNyk7Y3R4LnN0cm9rZSgpOyB9CiAgLy8gZWRnZXMKICBFLmZvckVh"
    "Y2goZT0+eyBjb25zdCBhPU5baWR4W2Uuc291cmNlXV0sIGI9TltpZHhbZS50YXJnZXRdXTsKICAgIGNvbnN0IGF4PWN4K2EueCwg"
    "YXk9Y3krYS55LCBieD1jeCtiLngsIGJ5PWN5K2IueTsKICAgIGNvbnN0IGFuZz1NYXRoLmF0YW4yKGJ5LWF5LGJ4LWF4KSwgcmI9"
    "cmFkaXVzKGIpOwogICAgY29uc3QgZXg9YngtTWF0aC5jb3MoYW5nKSpyYiwgZXk9YnktTWF0aC5zaW4oYW5nKSpyYjsKICAgIGNv"
    "bnN0IG9uID0gaG92ZXIgJiYgKGUuc291cmNlPT09aG92ZXJ8fGUudGFyZ2V0PT09aG92ZXIpOwogICAgY3R4LnN0cm9rZVN0eWxl"
    "PSBvbj8iIzBFN0M4NiI6IiNjNGNjZDQiOyBjdHgubGluZVdpZHRoPSBvbj8xLjg6MTsKICAgIGN0eC5iZWdpblBhdGgoKTtjdHgu"
    "bW92ZVRvKGF4LGF5KTtjdHgubGluZVRvKGV4LGV5KTtjdHguc3Ryb2tlKCk7CiAgICBjdHguZmlsbFN0eWxlPWN0eC5zdHJva2VT"
    "dHlsZTsgY3R4LmJlZ2luUGF0aCgpOwogICAgY3R4Lm1vdmVUbyhleCxleSk7IGN0eC5saW5lVG8oZXgtTWF0aC5jb3MoYW5nLS40"
    "KSo2LCBleS1NYXRoLnNpbihhbmctLjQpKjYpOwogICAgY3R4LmxpbmVUbyhleC1NYXRoLmNvcyhhbmcrLjQpKjYsIGV5LU1hdGgu"
    "c2luKGFuZysuNCkqNik7IGN0eC5jbG9zZVBhdGgoKTsgY3R4LmZpbGwoKTsgfSk7CiAgLy8gbm9kZXMKICBOLmZvckVhY2gobj0+"
    "eyBjb25zdCB4PWN4K24ueCwgeT1jeStuLnksIHI9cmFkaXVzKG4pOwogICAgY29uc3QgZGltID0gaG92ZXIgJiYgaG92ZXIhPT1u"
    "LmlkICYmICFFLnNvbWUoZT0+KGUuc291cmNlPT09aG92ZXImJmUudGFyZ2V0PT09bi5pZCl8fChlLnRhcmdldD09PWhvdmVyJiZl"
    "LnNvdXJjZT09PW4uaWQpKTsKICAgIGN0eC5nbG9iYWxBbHBoYSA9IGRpbT8wLjM1OjE7CiAgICBjdHguYmVnaW5QYXRoKCk7Y3R4"
    "LmFyYyh4LHksciwwLDcpO2N0eC5maWxsU3R5bGU9Y29sb3JPZihuLnR5cGUpO2N0eC5maWxsKCk7CiAgICBpZihuLmZpeGVkKXtj"
    "dHgubGluZVdpZHRoPTEuNTtjdHguc3Ryb2tlU3R5bGU9IiMxNjIwMkMiO2N0eC5iZWdpblBhdGgoKTtjdHguYXJjKHgseSxyKzMu"
    "NSwwLDcpO2N0eC5zdHJva2UoKTt9CiAgICBpZihzZWw9PT1uLmlkKXtjdHgubGluZVdpZHRoPTM7Y3R4LnN0cm9rZVN0eWxlPSIj"
    "MTYyMDJDIjtjdHguYmVnaW5QYXRoKCk7Y3R4LmFyYyh4LHksciwwLDcpO2N0eC5zdHJva2UoKTt9CiAgICBjdHguZ2xvYmFsQWxw"
    "aGE9MTsKICAgIGN0eC5maWxsU3R5bGU9IiMxNjIwMkMiO2N0eC5mb250PSI2MDAgMTJweCAiK2dldENvbXB1dGVkU3R5bGUoZG9j"
    "dW1lbnQuYm9keSkuZm9udEZhbWlseTsKICAgIGN0eC50ZXh0QWxpZ249ImNlbnRlciI7Y3R4LmZpbGxUZXh0KG4ubGFiZWwubGVu"
    "Z3RoPjI2P24ubGFiZWwuc2xpY2UoMCwyNCkrIuKApiI6bi5sYWJlbCwgeCwgeStyKzEzKTsgfSk7Cn0KZnVuY3Rpb24gbG9vcCgp"
    "eyB0aWNrKCk7IGRyYXcoKTsgZnJhbWVzKys7CiAgaWYocmVkdWNlICYmICFkcmFnSWQgJiYgZnJhbWVzPjIwMCl7IHJhZj1udWxs"
    "OyByZXR1cm47IH0KICByYWY9cmVxdWVzdEFuaW1hdGlvbkZyYW1lKGxvb3ApOyB9CmZ1bmN0aW9uIGVuc3VyZVJ1bm5pbmcoKXsg"
    "aWYocmFmPT1udWxsKXsgZnJhbWVzPTA7IHJhZj1yZXF1ZXN0QW5pbWF0aW9uRnJhbWUobG9vcCk7IH0gfQoKLyogLS0tLS0tLS0t"
    "LSBpbnRlcmFjY2nDs24gLS0tLS0tLS0tLSAqLwpmdW5jdGlvbiBub2RlQXQobXgsbXkpeyBjb25zdCBjeD1XLzIsY3k9SC8yOwog"
    "IGZvcihjb25zdCBuIG9mIE4peyBjb25zdCB4PWN4K24ueCx5PWN5K24ueSxyPXJhZGl1cyhuKSs0OyBpZigobXgteCkqKjIrKG15"
    "LXkpKioyPD1yKnIpIHJldHVybiBuLmlkOyB9IHJldHVybiBudWxsOyB9CmZ1bmN0aW9uIGxvY2FsWFkoZXYpeyBjb25zdCBiPWN2"
    "LmdldEJvdW5kaW5nQ2xpZW50UmVjdCgpOyByZXR1cm4gW2V2LmNsaWVudFgtYi5sZWZ0LCBldi5jbGllbnRZLWIudG9wXTsgfQpj"
    "di5hZGRFdmVudExpc3RlbmVyKCJwb2ludGVyZG93biIsZXY9PnsgY29uc3QgW214LG15XT1sb2NhbFhZKGV2KTsgY29uc3QgaWQ9"
    "bm9kZUF0KG14LG15KTsKICBpZighaWQpIHJldHVybjsgZHJhZ0lkPWlkOyBtb3ZlZD1mYWxzZTsgc3RhcnRYPW14OyBzdGFydFk9"
    "bXk7CiAgTltpZHhbaWRdXS5maXhlZD10cnVlOyBjdi5zZXRQb2ludGVyQ2FwdHVyZShldi5wb2ludGVySWQpOyBjdi5zdHlsZS5j"
    "dXJzb3I9ImdyYWJiaW5nIjsgZW5zdXJlUnVubmluZygpOyB9KTsKY3YuYWRkRXZlbnRMaXN0ZW5lcigicG9pbnRlcm1vdmUiLGV2"
    "PT57IGNvbnN0IFtteCxteV09bG9jYWxYWShldik7CiAgaWYoZHJhZ0lkKXsgaWYoTWF0aC5oeXBvdChteC1zdGFydFgsbXktc3Rh"
    "cnRZKT41KSBtb3ZlZD10cnVlOwogICAgY29uc3Qgbj1OW2lkeFtkcmFnSWRdXTsgbi54PW14LVcvMjsgbi55PW15LUgvMjsgbi52"
    "eD0wOyBuLnZ5PTA7IGVuc3VyZVJ1bm5pbmcoKTsgfQogIGVsc2UgeyBob3Zlcj1ub2RlQXQobXgsbXkpOyBjdi5zdHlsZS5jdXJz"
    "b3I9aG92ZXI/ImdyYWIiOiJkZWZhdWx0IjsgfSB9KTsKZnVuY3Rpb24gZW5kRHJhZygpeyBpZighZHJhZ0lkKSByZXR1cm47IGNv"
    "bnN0IG49TltpZHhbZHJhZ0lkXV07CiAgaWYobW92ZWQpeyBuLmZpeGVkPXRydWU7IH0gZWxzZSB7IG4uZml4ZWQ9ZmFsc2U7IHNl"
    "bGVjdChkcmFnSWQpOyB9CiAgY3Yuc3R5bGUuY3Vyc29yPSJncmFiIjsgZHJhZ0lkPW51bGw7IGVuc3VyZVJ1bm5pbmcoKTsgfQpj"
    "di5hZGRFdmVudExpc3RlbmVyKCJwb2ludGVydXAiLGVuZERyYWcpOwpjdi5hZGRFdmVudExpc3RlbmVyKCJwb2ludGVyY2FuY2Vs"
    "IixlbmREcmFnKTsKZG9jdW1lbnQuZ2V0RWxlbWVudEJ5SWQoInJlbGF5b3V0Iikub25jbGljaz0oKT0+eyBOLmZvckVhY2gobj0+"
    "eyBuLmZpeGVkPWZhbHNlOwogIG4udngrPShNYXRoLnJhbmRvbSgpLTAuNSkqNDsgbi52eSs9KE1hdGgucmFuZG9tKCktMC41KSo0"
    "OyB9KTsgZW5zdXJlUnVubmluZygpOyB9OwoKY29uc3QgRENfT1JERVI9WyJkYzpjcmVhdG9yIiwiZGM6c3ViamVjdCIsImRjOmRh"
    "dGUiLCJkYzppZGVudGlmaWVyIiwiZGM6c291cmNlIiwiZGM6bGljZW5zZSIsImRjOnJpZ2h0cyJdOwpjb25zdCBMQUJFTFM9eyJk"
    "YzpjcmVhdG9yIjoiQ3JlYXRvciIsImRjOnN1YmplY3QiOiJLZXl3b3JkcyIsImRjOmRhdGUiOiJEYXRlIiwKICJkYzppZGVudGlm"
    "aWVyIjoiSWRlbnRpZmllciIsImRjOnNvdXJjZSI6IlNvdXJjZSIsImRjOmxpY2Vuc2UiOiJMaWNlbnNlIiwiZGM6cmlnaHRzIjoi"
    "UmlnaHRzIiwKICJzY2hlbWE6bWVhc3VyZW1lbnRUZWNobmlxdWUiOiJNZWFzdXJlbWVudCB0ZWNobmlxdWUiLCJzY2hlbWE6dmFy"
    "aWFibGVNZWFzdXJlZCI6IlZhcmlhYmxlIG1lYXN1cmVkIiwKICJzY2hlbWE6ZGlzdHJpYnV0aW9uIjoiRGlzdHJpYnV0aW9uIiwi"
    "c2NoZW1hOnByb2dyYW1taW5nTGFuZ3VhZ2UiOiJMYW5ndWFnZSIsInNjaGVtYTppbnB1dCI6IklucHV0IiwKICJzY2hlbWE6b3V0"
    "cHV0IjoiT3V0cHV0Iiwic2NoZW1hOnNvZnR3YXJlVmVyc2lvbiI6IlZlcnNpb24iLCJzY2hlbWE6aXNCYXNlZE9uIjoiQmFzZWQg"
    "b24iLAogImJpb3NjaGVtYXM6cHJvZmlsZSI6IkJpb3NjaGVtYXMgcHJvZmlsZSIsCiAib250b2xvZ3k6b3JnYW5pc20iOiJPcmdh"
    "bmlzbSIsIm9udG9sb2d5OmFuYXRvbXkiOiJBbmF0b215Iiwib250b2xvZ3k6Y2VsbFR5cGUiOiJDZWxsIHR5cGUiLAogIm9udG9s"
    "b2d5OmFzc2F5IjoiQXNzYXkiLCJvbnRvbG9neTpkaXNlYXNlIjoiRGlzZWFzZSIsIm9udG9sb2d5OnBoZW5vdHlwZSI6IlBoZW5v"
    "dHlwZSIsCiAib250b2xvZ3k6b3BlcmF0aW9uIjoiT3BlcmF0aW9uIiwib250b2xvZ3k6bWV0cmljIjoiTWV0cmljIn07CmZ1bmN0"
    "aW9uIHByZXR0eUtleShrKXsgaWYoTEFCRUxTW2tdKSByZXR1cm4gTEFCRUxTW2tdOwogIGNvbnN0IGxvY2FsPWsuaW5jbHVkZXMo"
    "IjoiKT9rLnNwbGl0KCI6IilbMV06azsKICByZXR1cm4gbG9jYWwucmVwbGFjZSgvKFthLXpdKShbQS1aXSkvZywiJDEgJDIiKS5y"
    "ZXBsYWNlKC9eLi8sYz0+Yy50b1VwcGVyQ2FzZSgpKTsgfQpmdW5jdGlvbiBpc0xpbmsodil7IHJldHVybiAvXmh0dHBzPzpcL1wv"
    "Ly50ZXN0KHYpfHwvXjEwXC5cZHs0LH1cLy8udGVzdCh2KXx8L153d3dcLi8udGVzdCh2KTsgfQpmdW5jdGlvbiBjdXJpZUxpbmso"
    "dG9rKXsgdG9rPXRvay50cmltKCk7CiAgaWYoL15bQS1aYS16XVtcdy5dKjpbQS1aYS16MC05XVtcd10qJC8udGVzdCh0b2spKQog"
    "ICAgcmV0dXJuIGA8YSBjbGFzcz0iY3VyaWUiIGhyZWY9Imh0dHBzOi8vYmlvcmVnaXN0cnkuaW8vJHtlbmNvZGVVUklDb21wb25l"
    "bnQodG9rKX0iIHRhcmdldD0iX2JsYW5rIiByZWw9Im5vb3BlbmVyIj4ke2VzYyh0b2spfTwvYT5gOwogIHJldHVybiBlc2ModG9r"
    "KS5yZXBsYWNlKC9cWyhQT1IgQ09ORklSTUFSfFRPIENPTkZJUk0pKFteXF1dKilcXS9nLCc8c3BhbiBjbGFzcz0idG9kbyI+WyQx"
    "JDJdPC9zcGFuPicpOyB9CmZ1bmN0aW9uIHZhbEh0bWwoayx2KXsKICBpZihpZHhbdl0hPW51bGwpIHJldHVybiBgPGEgaHJlZj0i"
    "IyIgZGF0YS1uYXY9IiR7ZXNjKHYpfSI+JHtlc2Modil9PC9hPmA7CiAgaWYoaz09PSJkYzpzdWJqZWN0IikgcmV0dXJuIHYuc3Bs"
    "aXQoIiwiKS5tYXAodD0+YDxzcGFuIGNsYXNzPSJrdyI+JHtlc2ModC50cmltKCkpfTwvc3Bhbj5gKS5qb2luKCIgIik7CiAgaWYo"
    "aXNMaW5rKHYpKXsgY29uc3QgaHJlZj0vXjEwXC4vLnRlc3Qodik/KCJodHRwczovL2RvaS5vcmcvIit2KToodi5zdGFydHNXaXRo"
    "KCJ3d3cuIik/Imh0dHBzOi8vIit2OnYpOwogICAgcmV0dXJuIGA8YSBocmVmPSIke2VzYyhocmVmKX0iIHRhcmdldD0iX2JsYW5r"
    "IiByZWw9Im5vb3BlbmVyIj4ke2VzYyh2KX08L2E+YDsgfQogIGlmKGsuc3RhcnRzV2l0aCgib250b2xvZ3k6IikpIHJldHVybiB2"
    "LnNwbGl0KCIsIikubWFwKGN1cmllTGluaykuam9pbigiICIpOwogIGlmKC9eW0EtWmEtel1bXHcuXSo6W0EtWmEtejAtOV1bXHdd"
    "KiQvLnRlc3QodikpIHJldHVybiBjdXJpZUxpbmsodik7CiAgcmV0dXJuIGVzYyh2KS5yZXBsYWNlKC9cWyhQT1IgQ09ORklSTUFS"
    "fFRPIENPTkZJUk0pKFteXF1dKilcXS9nLCc8c3BhbiBjbGFzcz0idG9kbyI+WyQxJDJdPC9zcGFuPicpOwp9CmZ1bmN0aW9uIG1l"
    "dGFCbG9jayh0aXRsZSxlbnRyaWVzKXsgaWYoIWVudHJpZXMubGVuZ3RoKSByZXR1cm4gIiI7CiAgcmV0dXJuIGA8ZGl2IGNsYXNz"
    "PSJtZXRhd3JhcCI+PGRpdiBjbGFzcz0ibWV0YWhlYWQiPiR7dGl0bGV9PC9kaXY+YCsKICAgIGVudHJpZXMubWFwKChbayx2XSk9"
    "PmA8ZGl2IGNsYXNzPSJtZXRhcm93Ij48c3BhbiBjbGFzcz0ibWV0YWsiPiR7ZXNjKHByZXR0eUtleShrKSl9PC9zcGFuPjxzcGFu"
    "IGNsYXNzPSJtZXRhdiI+JHt2YWxIdG1sKGssdil9PC9zcGFuPjwvZGl2PmApLmpvaW4oIiIpK2A8L2Rpdj5gOyB9CgpmdW5jdGlv"
    "biBzZWxlY3QoaWQpeyBzZWw9aWQ7IGNvbnN0IG49TltpZHhbaWRdXTsgY29uc3QgbWV0YT1uLm1ldGF8fHt9OwogIGRvY3VtZW50"
    "LnF1ZXJ5U2VsZWN0b3JBbGwoIi5yYWlsIGJ1dHRvbiIpLmZvckVhY2goeD0+eC5jbGFzc0xpc3QudG9nZ2xlKCJhY3RpdmUiLHgu"
    "ZGF0YXNldC5pZD09PWlkKSk7CiAgY29uc3QgYmFzZSA9IGlkLmluY2x1ZGVzKCIvIikgPyBpZC5zbGljZSgwLGlkLmxhc3RJbmRl"
    "eE9mKCIvIikpIDogIiI7CiAgY29uc3QgZGM9W107IERDX09SREVSLmZvckVhY2goaz0+eyBpZihtZXRhW2tdKSBkYy5wdXNoKFtr"
    "LG1ldGFba11dKTsgfSk7CiAgT2JqZWN0LmtleXMobWV0YSkuZm9yRWFjaChrPT57IGlmKGsuc3RhcnRzV2l0aCgiZGM6IikmJmsh"
    "PT0iZGM6dGl0bGUiJiZrIT09ImRjOmRlc2NyaXB0aW9uIiYmIURDX09SREVSLmluY2x1ZGVzKGspKSBkYy5wdXNoKFtrLG1ldGFb"
    "a11dKTsgfSk7CiAgY29uc3Qgb250bz1PYmplY3Qua2V5cyhtZXRhKS5maWx0ZXIoaz0+ay5zdGFydHNXaXRoKCJvbnRvbG9neToi"
    "KSkubWFwKGs9PltrLG1ldGFba11dKTsKICBjb25zdCBleD1PYmplY3Qua2V5cyhtZXRhKS5maWx0ZXIoaz0+ay5zdGFydHNXaXRo"
    "KCJzY2hlbWE6Iil8fGsuc3RhcnRzV2l0aCgiYmlvc2NoZW1hczoiKSkubWFwKGs9PltrLG1ldGFba11dKTsKICBjb25zdCBkPWRv"
    "Y3VtZW50LmdldEVsZW1lbnRCeUlkKCJkZXRhaWwiKTsKICBkLmlubmVySFRNTCA9IGA8YnV0dG9uIGNsYXNzPSJjbG9zZSIgYXJp"
    "YS1sYWJlbD0iQ2VycmFyIj7DlzwvYnV0dG9uPjxkaXYgY2xhc3M9InJlc2l6ZXIiIHRpdGxlPSJBanVzdGFyIHRhbWHDsW8iPjwv"
    "ZGl2PgogICAgPGRpdiBjbGFzcz0iZHNjcm9sbCI+PGRpdiBjbGFzcz0iaGVhZCI+PHNwYW4gY2xhc3M9ImNoaXAiIHN0eWxlPSJi"
    "YWNrZ3JvdW5kOiR7ZXNjKGNvbG9yT2Yobi50eXBlKSl9Ij4ke2VzYyhuLnR5cGUpfTwvc3Bhbj4KICAgIDxoMz4ke2VzYyhuLmxh"
    "YmVsKX08L2gzPiR7bi5kZXNjcmlwdGlvbj9gPHAgY2xhc3M9ImRlc2MiPiR7ZXNjKG4uZGVzY3JpcHRpb24pfTwvcD5gOiIifTwv"
    "ZGl2PgogICAgPGRpdiBjbGFzcz0iYm9keSI+JHttZXRhQmxvY2soIk1ldGFkYXRhIMK3IER1YmxpbiBDb3JlIixkYyl9JHttZXRh"
    "QmxvY2soIk9udG9sb2d5IGFubm90YXRpb24iLG9udG8pfSR7bWV0YUJsb2NrKCJFeHRyYSDCtyBzY2hlbWEub3JnIC8gQmlvc2No"
    "ZW1hcyIsZXgpfSR7bWRUb0h0bWwobi5ib2R5LCBiYXNlKX08L2Rpdj48L2Rpdj5gOwogIGRvY3VtZW50LmdldEVsZW1lbnRCeUlk"
    "KCJ3cmFwIikuY2xhc3NMaXN0LmFkZCgiZGV0YWlsLW9wZW4iKTsKICBkLnF1ZXJ5U2VsZWN0b3IoIi5jbG9zZSIpLm9uY2xpY2s9"
    "Y2xvc2U7CiAgYXR0YWNoUmVzaXplcihkKTsKICBkLnF1ZXJ5U2VsZWN0b3JBbGwoIltkYXRhLW5hdl0iKS5mb3JFYWNoKGE9PmEu"
    "b25jbGljaz0gZT0+e2UucHJldmVudERlZmF1bHQoKTsKICAgIGlmKGlkeFthLmRhdGFzZXQubmF2XSE9bnVsbCkgc2VsZWN0KGEu"
    "ZGF0YXNldC5uYXYpO30pOwp9CmZ1bmN0aW9uIGNsb3NlKCl7IHNlbD1udWxsOyBkb2N1bWVudC5nZXRFbGVtZW50QnlJZCgid3Jh"
    "cCIpLmNsYXNzTGlzdC5yZW1vdmUoImRldGFpbC1vcGVuIik7CiAgZG9jdW1lbnQucXVlcnlTZWxlY3RvckFsbCgiLnJhaWwgYnV0"
    "dG9uIikuZm9yRWFjaCh4PT54LmNsYXNzTGlzdC5yZW1vdmUoImFjdGl2ZSIpKTsgfQoKLyogLS0tLS0tLS0tLSByYWlsICsgbGVn"
    "ZW5kIC0tLS0tLS0tLS0gKi8KY29uc3QgcmFpbD1kb2N1bWVudC5nZXRFbGVtZW50QnlJZCgicmFpbCIpOwpjb25zdCBncm91cHM9"
    "e307IE4uZm9yRWFjaChuPT57KGdyb3Vwc1tuLnR5cGVdPWdyb3Vwc1tuLnR5cGVdfHxbXSkucHVzaChuKTt9KTsKY29uc3QgVFlQ"
    "RV9PUkRFUj1bIkluZGV4IiwiRGF0YXNldCIsIlBpcGVsaW5lIiwiQW5hbHlzaXMiLCJDZWxsSWRlbnRpdHkiLCJPcGVuUXVlc3Rp"
    "b24iLCJNZXRyaWMiLCJMb2ciXTsKY29uc3QgX29yZD10PT57Y29uc3QgaT1UWVBFX09SREVSLmluZGV4T2YodCk7cmV0dXJuIGk8"
    "MD85OTppO307ClsuLi5PYmplY3Qua2V5cyhncm91cHMpXS5zb3J0KChhLGIpPT5fb3JkKGEpLV9vcmQoYil8fGEubG9jYWxlQ29t"
    "cGFyZShiKSkuZm9yRWFjaCh0PT57IGNvbnN0IGg9ZG9jdW1lbnQuY3JlYXRlRWxlbWVudCgiaDIiKTtoLnRleHRDb250ZW50PXQ7"
    "cmFpbC5hcHBlbmRDaGlsZChoKTsKICBncm91cHNbdF0uZm9yRWFjaChuPT57IGNvbnN0IGJ0bj1kb2N1bWVudC5jcmVhdGVFbGVt"
    "ZW50KCJidXR0b24iKTtidG4uZGF0YXNldC5pZD1uLmlkOwogICAgYnRuLmlubmVySFRNTD1gPHNwYW4gY2xhc3M9ImRvdCIgc3R5"
    "bGU9ImJhY2tncm91bmQ6JHtlc2MoY29sb3JPZihuLnR5cGUpKX0iPjwvc3Bhbj4ke2VzYyhuLmxhYmVsKX1gOwogICAgYnRuLm9u"
    "Y2xpY2s9KCk9PnNlbGVjdChuLmlkKTsgcmFpbC5hcHBlbmRDaGlsZChidG4pOyB9KTsgfSk7CmNvbnN0IHVzZWQ9Wy4uLm5ldyBT"
    "ZXQoTi5tYXAobj0+bi50eXBlKSldOwpkb2N1bWVudC5nZXRFbGVtZW50QnlJZCgibGVnZW5kIikuaW5uZXJIVE1MPXVzZWQubWFw"
    "KHQ9PgogIGA8c3Bhbj48c3BhbiBjbGFzcz0iZG90IiBzdHlsZT0iYmFja2dyb3VuZDoke2VzYyhjb2xvck9mKHQpKX0iPjwvc3Bh"
    "bj4ke2VzYyh0KX08L3NwYW4+YCkuam9pbigiIik7CmRvY3VtZW50LmdldEVsZW1lbnRCeUlkKCJtZXRhIikudGV4dENvbnRlbnQ9"
    "YCR7Ti5sZW5ndGh9IGNvbmNlcHRzIMK3ICR7RS5sZW5ndGh9IGxpbmtzYDsKCndpbmRvdy5hZGRFdmVudExpc3RlbmVyKCJyZXNp"
    "emUiLHJlc2l6ZSk7IHJlc2l6ZSgpOyBsb29wKCk7Cjwvc2NyaXB0Pgo8L2JvZHk+CjwvaHRtbD4="
)


def split_frontmatter(text: str):
    lines = text.splitlines()
    if not lines or lines[0].strip() != "---":
        return {}, text
    for i in range(1, len(lines)):
        if lines[i].strip() == "---":
            fm = lines[1:i]
            body = "\n".join(lines[i + 1:]).lstrip("\n")
            return parse_fm(fm), body
    return {}, text


def parse_fm(fm_lines):
    meta = {}
    for ln in fm_lines:
        m = FM_RE.match(ln)
        if not m:
            continue
        key, val = m.group(1), m.group(2).strip()
        if len(val) >= 2 and val[0] == val[-1] and val[0] in "'\"":
            val = val[1:-1]
        meta[key] = val
    return meta


def norm_id(base_dir: str, link: str) -> str:
    parts = base_dir.split("/") if base_dir else []
    for seg in link.split("/"):
        if seg == "..":
            if parts:
                parts.pop()
        elif seg in ("", "."):
            continue
        else:
            parts.append(seg)
    return "/".join(parts)


def build(bundle: Path):
    md_files = sorted(bundle.rglob("*.md"))
    ids, raw = set(), {}
    for path in md_files:
        rel = path.relative_to(bundle).as_posix()
        node_id = rel[:-3] if rel.endswith(".md") else rel
        ids.add(node_id)
        raw[node_id] = (path, rel)
    nodes, edges, seen = [], [], set()
    for node_id, (path, rel) in raw.items():
        text = path.read_text(encoding="utf-8")
        meta, body = split_frontmatter(text)
        ntype = meta.get("type") or RESERVED_TYPE.get(Path(rel).name, "concept")
        label = meta.get("dc:title") or node_id
        desc = meta.get("dc:description", "")
        nodes.append({"id": node_id, "type": ntype, "label": label,
                      "description": desc, "meta": meta, "body": body})
        base_dir = "/".join(node_id.split("/")[:-1])
        for target in LINK_RE.findall(body):
            link = target.split("#")[0].strip()
            if not link or "://" in link or link.startswith("mailto:"):
                continue
            if not link.endswith(".md"):
                continue
            tid = norm_id(base_dir, link[:-3])
            if tid == node_id or tid not in ids:
                continue
            key = (node_id, tid)
            if key in seen:
                continue
            seen.add(key)
            edges.append({"source": node_id, "target": tid})
    # Per-project override, if the bundle provides one.
    flow_order = []
    fo = bundle / FLOW_ORDER_FILE
    if fo.is_file():
        flow_order = [
            ln.strip() for ln in fo.read_text(encoding="utf-8").splitlines()
            if ln.strip() and not ln.strip().startswith("#")
        ]

    def _flow_key(n):
        if flow_order:
            i = flow_order.index(n["id"]) if n["id"] in flow_order else len(flow_order)
            return (0, i, n["id"])
        t = n.get("type") or ("Index" if n["id"] == "index"
                              else "Log" if n["id"] == "log" else "")
        j = TYPE_ORDER.index(t) if t in TYPE_ORDER else len(TYPE_ORDER)
        return (0, j, n["id"])

    nodes.sort(key=_flow_key)
    edges.sort(key=lambda e: (e["source"], e["target"]))
    return {"nodes": nodes, "edges": edges, "colors": COLORS}


def bundle_title(bundle: Path) -> str:
    """Title of the bundle, taken from `dc:title` in okf/index.md.

    Falls back to the name of the directory that contains okf/ (i.e. the repo),
    so the viewer NEVER inherits the name of another project.
    """
    idx = bundle / "index.md"
    if idx.is_file():
        text = idx.read_text(encoding="utf-8", errors="replace")
        fm = extract_frontmatter(text) if "extract_frontmatter" in globals() else None
        if fm is None:
            lines = text.splitlines()
            if lines and lines[0].strip() == "---":
                for i in range(1, len(lines)):
                    if lines[i].strip() == "---":
                        fm = "\n".join(lines[1:i])
                        break
        if fm:
            m = re.search(r'^\s*dc:title\s*:\s*(.+?)\s*$', fm, re.M)
            if m:
                return m.group(1).strip().strip('"').strip("'")
    parent = bundle.resolve().parent.name
    return parent or bundle.resolve().name


def main(bundle: Path, out: Path) -> int:
    if not bundle.is_dir():
        print(f"ERROR: '{bundle}' is not a directory.")
        return 1
    data = build(bundle)
    head = base64.b64decode(HEAD_B64).decode("utf-8").rstrip("\n")

    # The template carries the title of the first project that used OKF. Replace
    # it with this bundle's own title, or the viewer would be mislabelled.
    title = bundle_title(bundle)
    esc = (title.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;"))
    head = re.sub(r"<title>.*?</title>", f"<title>{esc} — OKF viewer</title>", head, count=1)
    head = re.sub(r"<h1>.*?</h1>", f"<h1>{esc}</h1>", head, count=1)
    tail = base64.b64decode(TAIL_B64).decode("utf-8").lstrip("\n")
    payload = json.dumps(data, ensure_ascii=False)
    # The payload goes inside <script>: a node whose text has "</script>" would
    # close the element. Escape the HTML-significant characters (and the two JS
    # line terminators) as \uXXXX; JSON.parse and the JS engine read them back
    # as the same characters.
    for ch in ("<", ">", "&", " ", " "):
        payload = payload.replace(ch, f"\\u{ord(ch):04x}")
    html = head + "\nconst DATA = " + payload + ";\n" + tail
    out.write_text(html, encoding="utf-8")
    print(f"OK: viewer generated -> {out}  ({len(data['nodes'])} nodes, {len(data['edges'])} edges)")
    return 0


if __name__ == "__main__":
    if len(sys.argv) != 3:
        print("Usage: python3 generate_viewer.py path/to/bundle/okf output.html")
        raise SystemExit(2)
    raise SystemExit(main(Path(sys.argv[1]), Path(sys.argv[2])))
