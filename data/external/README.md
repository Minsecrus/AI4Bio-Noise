# External Reference Data (`data/external/`)

将外部确定性核验底表下载到此目录（`.csv` 已在 `.gitignore` 中忽略，不提交大文件到 Git）：

## Crossref Retraction Watch Dataset
- **官方仓库**：https://gitlab.com/crossref/retraction-watch-data
- **目标文件名**：`data/external/retraction_watch.csv`
- **更新策略**：每工作日更新；在 `2027-03-31` 封库日务必拉取最新版本并记录下载日期后重跑 `scripts/verify_status.py`。
