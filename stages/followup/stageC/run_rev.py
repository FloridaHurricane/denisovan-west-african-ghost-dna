import sim2d as S, time
from multiprocessing import Pool
if __name__ == "__main__":
    jobs = [(m, r) for r in range(40) for m in S.MODELS][::-1]; t0 = time.time(); n = 0
    with Pool(4) as p:
        for m, r, el in p.imap_unordered(S.job, jobs):
            n += 1
            if n % 20 == 0: print(n, "%.0fs" % (time.time() - t0), flush=True)
    print("FINISHED", flush=True)
