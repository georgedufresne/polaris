def block(path, age):
    """One age block of a MIST-format fixed-width isochrone file, as a frame with ISO_COLUMNS."""
    with open(path, "rb") as fh:
        hdr = 0
        for line in fh:
            if not line.startswith(b"#"):
                break
            hdr += len(line)
        rl = len(line)
        n = (os.path.getsize(path) - hdr) // rl
        t = age * 1e9

        def age_at(i):
            fh.seek(hdr + i * rl)
            return float(fh.read(rl).split()[1])

        def first(pred):
            lo, hi = 0, n
            while lo < hi:
                mid = (lo + hi) // 2
                if pred(age_at(mid)):
                    hi = mid
                else:
                    lo = mid + 1
            return lo
        a, b = first(lambda x: x >= t * (1 - 1e-6)), first(lambda x: x > t * (1 + 1e-6))
        fh.seek(hdr + a * rl)
        d = np.loadtxt(fh.read((b - a) * rl).decode().splitlines())
    return pd.DataFrame(d, columns=ISO_COLUMNS[: d.shape[1]])
