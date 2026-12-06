from huggingface_hub import HfApi
api = HfApi()
n = 0
with open("out/og2_files.txt", "w") as fo:
    for f in api.list_repo_tree("arcinstitute/opengenome2", repo_type="dataset", recursive=True):
        size = getattr(f, "size", None)
        fo.write(f"{f.path}\t{size}\n")
        n += 1
print("entries:", n)
