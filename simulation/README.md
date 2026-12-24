# How to run (Mac)

Needs Python 3, numpy and the Apple command line tools.

```
clang -O3 -shared -fPIC -o heat.dylib heat.c
mkdir -p out
python3 test_slab.py
python3 sim.py '{"name":"drilled","core":"B","wall":2.0}'
```

Core `A` has no water, `B` has drilled holes and `C` has the loop. Results are saved in `out/`.
