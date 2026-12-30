include: "workflows/test.smk"

# A rule in an included file is never the default target, so the entry point names it.
rule default:
    default_target: True
    input: rules.all.input
