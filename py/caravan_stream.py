# Read Caravan v1.6 (csv version, Zenodo record 15530022, Caravan-csv.tar.gz) and keep only
# daily streamflow and catchment attributes.
# Usage: python3 caravan_stream.py <archive.tar.gz> <outdir>
# Output: <out>/streamflow/<gauge_id>.csv (date, streamflow), <out>/attributes/*.csv
import sys, tarfile, csv, io, os
src = sys.argv[1]; out = sys.argv[2]
os.makedirs(os.path.join(out, "streamflow"), exist_ok=True); os.makedirs(os.path.join(out, "attributes"), exist_ok=True)
n = 0
with tarfile.open(src, mode="r|gz") as tf:
    for m in tf:
        if not m.isfile(): continue
        name = m.name.replace("\\", "/"); base = os.path.basename(name)
        if "/attributes/" in name and base.endswith(".csv"):
            sub = name.split("/attributes/")[1].replace("/", "__")
            with open(os.path.join(out, "attributes", sub), "wb") as f: f.write(tf.extractfile(m).read())
        elif "/timeseries/csv/" in name and base.endswith(".csv"):
            rd = csv.reader(io.StringIO(tf.extractfile(m).read().decode("utf-8")))
            hdr = next(rd); i_d = hdr.index("date"); i_q = hdr.index("streamflow")
            with open(os.path.join(out, "streamflow", base), "w") as f:
                f.write("date,streamflow\n")
                for row in rd: f.write(row[i_d] + "," + row[i_q] + "\n")
            n += 1
            if n % 500 == 0: print(n, name, flush=True)
print("done", n, flush=True)
