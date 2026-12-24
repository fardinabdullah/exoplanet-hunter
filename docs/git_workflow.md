# Git workflow

Think of a **commit** as a labelled save point, and **push** as uploading your
save points to GitHub.

1. See what changed: `git status`, then `git diff`
2. Choose files for the next save point: `git add <file>`
3. Save: `git commit -m "feat: add BLS search"`
4. Upload: `git push`

pre-commit checks your files at step 3. If it fixes something, the commit stops:
run `git add` and `git commit` again. After step 4, GitHub Actions runs ruff and
pytest. A green tick means both passed.

| Prefix | Use for |
|---|---|
| `feat:` | new feature |
| `fix:` | bug fix |
| `docs:` | documentation |
| `test:` | tests |
| `chore:` / `ci:` | setup and automation |

Each phase has one GitHub Issue. Write `Closes #2` in a commit message to close
issue 2 when the commit is pushed.
