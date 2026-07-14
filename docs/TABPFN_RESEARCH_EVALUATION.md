# 几何特征与 TabPFN-v3 残差叠加评估

## 直接结论

真正有效的新信号来自便宜几何/RAC 描述符，不是 Uni-MOF 嵌入本身。把 Zeo++
孔道量与 molSimplify 全骨架 RAC 加到 TuTraSt 物理输出后，TabPFN-OOD 在原论文
MD 金标准上达到：

- 2 倍内 60.5%，`sqrt(10)` 倍内 83.0%，10 倍内 97.0%；
- log-MAE 0.293、log-RMSE 0.372；
- Spearman 0.697。

相对单参数倍率，log-MAE 降低约 8.7%，RMSE 降低约 13.3%，Spearman 提高
0.043；20 次相同外层重复的 95% 区间分别为 `[-0.0397,-0.0087]`、
`[-0.0738,-0.0211]` 和 `[+0.0147,+0.0656]`，均稳定有利。相对更强的仿射
基线，误差改善的区间仍跨零，但排序提升稳定为正：中位 `+0.0450`，95% 区间
`[+0.0201,+0.0669]`。

这已经证明新几何信息改善了材料筛选排序；但 TabPFN-v3 许可证禁止生产和商业
使用，所以当前仍只能作为研究证据，不能直接进入生产默认路径。

## 模型与特征

残差层不替代 PES、拓扑、势垒或 TuTraSt 速率：

```text
target residual = log10(D_MD) - log10(D_TuTraSt)
prediction      = log10(D_TuTraSt) + ML residual
```

基础特征是预测时已有的方向 `log10(D)`、突破势垒、晶轴，以及晶体内方向摘要。
新增结构特征包括：

- Zeo++：LCD、PLD、可达面积/体积、通道和口袋计数；CH4 探针半径 1.86 Å；
- molSimplify：展开完整晶胞后的图/距离加权全骨架 RAC，深度 6；
- Uni-MOF：官方 631k MOF/COF 预训练模型的 512 维 CLS 嵌入，仅作迁移消融。

全硅沸石没有金属中心，因此没有伪造 MOF 金属/配体 RAC，而是使用全骨架 RAC。
pyzeo 在 29 个 CIF 上发生原生内核硬退出，提取器用独立子进程隔离；Zeo++ 完整
成功 86/115，molSimplify 成功 114/115，缺失值只用训练折中位数和缺失标记处理。
pyzeo 0.2.0 不暴露 Monte Carlo 种子，面积/体积描述符重算时可能有轻微采样波动。
Uni-MOF 为 115/115，官方 checkpoint SHA-256 为
`f97e55afe1d84063f67bb0ea2bdce9caa281b1e0cd6e38fb73fd2a2d696a65f5`。

## 泄漏控制

- 200 个 MD 阳性方向，197 个可做残差回归，3 个零预测保持失败；
- 112 个晶体，5 折按晶体分组并重复 20 次，轴从不跨折；
- IZA 名称只作分组键，不进入特征；
- 每折只根据训练晶体的平均残差选择最多 24 个外部特征；
- 插补中位数和缺失标记都只由训练晶体确定；
- default、OOD、基础/几何/嵌入特征使用完全相同的外层划分；
- 报告不保存逐方向 ML 预测。

## 消融结果

下表为 20 次外层重复的中位数：

| 方法 | 2 倍内 | sqrt(10) 倍内 | 10 倍内 | log-MAE | log-RMSE | Spearman |
|---|---:|---:|---:|---:|---:|---:|
| 未校准 TuTraSt | 34.5% | 59.0% | 92.0% | 0.469 | 0.559 | 0.659 |
| 单参数倍率 | 59.5% | 77.5% | 95.5% | 0.321 | 0.430 | 0.655 |
| 仿射 `log(D)` | **61.0%** | 81.5% | 96.5% | 0.302 | 0.397 | 0.650 |
| TabPFN default，基础 | 60.0% | 81.0% | 96.5% | 0.304 | 0.399 | 0.646 |
| TabPFN OOD，基础 | 60.8% | 81.3% | 96.3% | 0.305 | 0.399 | 0.652 |
| TabPFN default，几何/RAC | 59.5% | 81.8% | 96.5% | 0.295 | 0.378 | 0.690 |
| TabPFN OOD，几何/RAC | 60.5% | **83.0%** | **97.0%** | **0.293** | **0.372** | **0.697** |
| TabPFN default，Uni-MOF | 58.0% | 77.8% | — | 0.323 | 0.424 | 0.616 |
| TabPFN default，几何+Uni-MOF | 58.8% | 80.8% | 96.0% | 0.305 | 0.399 | 0.680 |

Uni-MOF 单独显著退化，组合也稀释几何增益。原因与其预训练域一致：它学习的是
MOF/COF 气体吸附表示，不是全硅沸石方向扩散。当前不应把 512 维嵌入加入候选。

## 可生产模型检查

用相同折内特征选择测试了无 TabPFN 许可证限制的 ExtraTrees 与直方图梯度提升。
二者 RMSE 约 0.392–0.394、Spearman 约 0.664–0.666，但 2 倍命中率低于仿射
基线，且相对仿射的误差/排序重复区间跨零。因此目前还不能声称获得了可部署的
主准确率提升。

生产上的下一步不是启用受限 checkpoint，而是把已经验证有效的孔道曲折度、
横截面波动、PLD/LCD 等特征接入开放模型，并用更大的同温度、同力场 MD 训练集
再训。独立 4194 沸石 MD 数据上的开放梯度提升已达到 log-RMSE 0.361、R2 0.904，
说明该方向在数据规模足够时成立；详见 `docs/EXTERNAL_MD_BENCHMARKS.md`。

## 许可证与运行环境

- `tabpfn==8.0.8`，PyTorch 2.13.0，Apple Silicon MPS；
- default checkpoint SHA-256：
  `311ce18d97e9533d8585eaadafe040fbdd8070533209ed8696641dadc97a7301`；
- OOD checkpoint SHA-256：
  `fe1a5aa90cdd7f06e8736a68015b1bb570a413bd302de2d1038364272a8c24d6`；
- TabPFN-3 License v1.0 仅允许非商业研究/内部评估，禁止生产和商业决策；
- 所有权重保留在外部目录，未复制进项目或 GitHub。

主要机器报告：

- `validation_reports/tutrast_2019_geometry_ml_production_candidate.json`
- `validation_reports/tutrast_2019_tabpfn_v3_unimof_ablation_research.json`
- `validation_reports/tutrast_2019_tabpfn_v3_combined_features_research.json`
