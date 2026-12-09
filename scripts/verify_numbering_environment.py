import hashlib
import pathlib
import subprocess
import importlib.metadata
import anarci
assert importlib.metadata.version("anarci")=="2026.2.13.2"
assert "HMMER 3.4" in subprocess.check_output(["hmmscan","-h"],text=True)
base=pathlib.Path(anarci.__file__).parent/"dat/HMMs"
hashes={"ALL.hmm":"60051f5a838704eb97fe39488f23894aa335ddadd24ad72b241f6e1cea6829ee",
"ALL.hmm.h3p":"4f66bde5bdd1766ae0d880ca5aa1b50b5c09c58a3b6c34a6a9ca8f0ddea63c07",
"ALL.hmm.h3m":"51635b8c6bae5f7a43effbb943ef29c1fefb7641c766ce95cf281ad18bc65ab0",
"ALL.hmm.h3i":"bfd9b15a083a5e7af186e7f5be28b6fab6b8ccf123b62043d26086d9d4ae1be8",
"ALL.hmm.h3f":"ae7b65199339c633096b2106448a29b35cafd3cbfb9868550d103049a43ad7a8"}
for f,h in hashes.items():
    assert hashlib.sha256((base/f).read_bytes()).hexdigest()==h,f
print("ANARCI 2026.2.13.2; HMMER 3.4; five database files verified")
