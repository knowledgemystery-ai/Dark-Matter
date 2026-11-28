# Preserve the frozen high-gap geometry source at its original import

The high-gap canary and both workers bind the byte hash of their
geometry source, not just the JSON it returns. The later older-chart
reader added an optional callback to export selected rows. That
callback preserved the older JSON but changed the import's source
hash and could prevent reproducing the original held-node archives
from one checkout.

Restore the original geometry module verbatim at its canonical
path. Move the optional older-chart export to a separately named
analysis module. The existing active worker has always used the
frozen original and is not restarted or modified. Both the
original stock/real-Pauli canary and the older-chart receipt
reproduce their existing exact bytes after the split. They answer
different questions and neither gate was widened.
