"""
Tools that let people and AI agents answer gnomAD questions with the toolbox's own code.

Every answer comes from running gnomad_toolbox functions (``load_data``,
``filtering``, ``analysis``) on the public gnomAD release Hail Tables in a local Hail
session, and is returned together with the exact code that ran, what each step does,
and the filters it did and did not apply.
"""
