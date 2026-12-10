"""
Scripts for questions that read a whole release Table, to run on a Hail cluster.

A laptop reads the exome Table (257 GB) or the genome Table (703 GB) in hours; a
cluster reads it in minutes. These scripts run the same toolbox functions as the
local tools, start Hail on the cluster they are submitted to (Dataproc, or
Query-on-Batch), and write their answer to ``--output``. ``--test`` reads only
chr22, as Hail's general advice suggests for a first run, and ``--local`` runs on
this machine instead. See docs/running_at_scale.md.
"""
