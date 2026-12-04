# model/ — 训练好的模型文件

## step2_vega/ （随仓库分发）

| 文件 | 大小 | 说明 |
|---|---|---|
| `CD4T/vega_params.pt` | ~16 MB | CD4T VEGA 模型权重（PyTorch state dict） |
| `CD4T/vega_attr.pkl` | ~193 B | 模型属性 |
| `CD4T/vega_history.pkl` | ~500 B | 训练历史 |
| `CD8T/vega_params.pt` 等 | 同上 | CD8T VEGA 模型 |

完整模型（含 `anndata.h5ad`，194/161 MB）超出 GitHub 单文件 100 MB 限制，
托管在外部存储（见 README "Model weights" 一节，**TODO: 上传 Zenodo/OSF 后替换链接**）。
加载推理示例：

```python
import vega
model = vega.VEGA.load("model/step2_vega/CD4T")   # 需完整目录（含 anndata.h5ad）
```

## step1_rf/ （不随仓库分发，.gitignore 屏蔽 *.RData）

Stage 1 的随机森林模型以 `save.image()` 工作区形式保存，共 6 个文件：

- `BatchAll_Enrichmatrix_result2_CD4T_Set13/14/15.RData`（136/197/134 MB）
- `BatchAll_Enrichmatrix_result2_CD8T_Set13/14/15.RData`（105/161/104 MB）

Set13/14/15 分别对应 AUCell / GSVA / UCell 三种打分方法训练的 10 折 RF 集成模型。
这些文件托管在外部存储（**TODO: 链接**），下载后放入 `model/step1_rf/` 即可被
`code/step1_rf/run_pipeline.R --steps 5` 的集成预测部分直接使用。
