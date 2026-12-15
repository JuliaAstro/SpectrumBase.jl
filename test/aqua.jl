using Aqua: test_all

# UnitfulEquivalences is only loaded by the Unitful extension.
test_all(SpectrumBase; stale_deps = (ignore = [:UnitfulEquivalences],))
