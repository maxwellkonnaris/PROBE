# Changes

## 0.1.1

* Assess findings across finished main runs. Report failed and empty runs separately, distinguish nondetection from unavailable tests, and require at least two finished runs to assess stability.

## 0.1.0

* Retain successful configurations after a failed or empty primary run. Report unresolvable setting effects explicitly and show coverage in the workflow selector and reports.
* Exercise the installed wheel and VSEARCH on Linux, macOS and Windows, including Python 3.10 on Linux.
* Maintain the shared DADA2 and ALDEx3 adapters here. Biowzrd tests its copies against this tag.

## 0.1.0.dev2

The Python distribution is now `probe-sequencing` and the import is `probe_sequencing`. The `probe` command is unchanged. Use a fresh environment when migrating an earlier installation to avoid overlapping command launchers.

## 0.1.0.dev1

First independent PROBE development build. Includes the workflow and step sensitivity engines, matrix benchmarks, experimental design, nf-core/ampliseq planning, ALDEx3 stability, a synthetic walkthrough, local browser workbench and JSON interface. Extracted from Biowzrd 0.11.0rc3.dev6.
