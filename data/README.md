# SSVEP Benchmark · S1

本目录保留了实验使用的四份输入文件，内容按收到的原件逐字节保存。数据由清华大学脑机接口研究组发布，来自 [SSVEP Benchmark 官方下载页](https://bci.med.tsinghua.edu.cn/download.html) 所列数据集。仓库只收录 S1。原始说明中的 35 名被试指完整数据集。

| 文件 | 作用 |
| --- | --- |
| [S1.mat.7z](S1.mat.7z) | S1 的全部 240 条试次，Git LFS 存储。解压得到 `S1.mat` |
| [Freq_Phase.mat](Freq_Phase.mat) | 原始目标编号与刺激频率、刺激相位的对应关系。程序只取 `freqs` |
| [64-channels.loc](64-channels.loc) | 64 个电极的编号、角度、半径及名称，Oz 对应第 62 行 |
| [Readme.txt](Readme.txt) | 数据发布者提供的实验流程、采集参数和矩阵说明 |

## 从原始编号定位一条记录

解压后在仓库根目录的 MATLAB 中运行以下代码。

```matlab
D = load('data/S1.mat','data');
F = load('data/Freq_Phase.mat','freqs');
size(D.data)                       % 64 × 1500 × 40 × 6
F.freqs(3)                         % 10 Hz
x = squeeze(D.data(62,:,3,4));     % Oz，第 3 个目标，第 4 轮
```

矩阵四维依次是电极、采样点、原始目标编号、轮次。每条记录包含 0.5 秒提示、5 秒闪烁和 0.5 秒空屏，文件中的采样率为 250 Hz。目标编号按屏幕布局排列，不能直接按升序频率解释。主程序先将数据按频率重排，独立复核保留文件顺序。

## 下载与校验

若压缩包只有约 130 字节，说明本地只有 LFS 指针。在仓库根目录执行 `git lfs install` 和 `git lfs pull`。也可以从[数据集官网](https://bci.med.tsinghua.edu.cn/download.html)的 **Benchmark Dataset** 栏下载 S1，解压后把 `S1.mat` 放在本目录。

| 文件 | 字节数 | SHA-256 |
| --- | ---: | --- |
| S1.mat.7z | 105644644 | `2e72ca82202ad82268c45a204cc19ae9df6e4866c62b4ecd1e2a367ec14f601e` |
| S1.mat | 105899195 | `95a3cf27b7e2b58962df1127b86a85d4c2c69266ab2490bb0b9cc10d14726d96` |

在 Windows PowerShell 中可运行 `Get-FileHash data/S1.mat.7z -Algorithm SHA256`。四份原件的校验值见 [SHA256SUMS](SHA256SUMS)，Linux 下可在本目录执行 `sha256sum -c SHA256SUMS`。

## 引用与许可信息

Yijun Wang, Xiaogang Chen, Xiaorong Gao, Shangkai Gao. [A Benchmark Dataset for SSVEP-Based Brain–Computer Interfaces](https://doi.org/10.1109/TNSRE.2016.2627556). *IEEE Transactions on Neural Systems and Rehabilitation Engineering*, 25(10), 1746–1752, 2017.

[MOABB 的 Wang2016 元数据](https://github.com/NeuroTechX/moabb/blob/develop/moabb/datasets/ssvep_wang.py)将数据许可标为 [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/)。使用数据时请保留原始作者、来源和许可信息，并说明所做修改。本仓库的分析代码、图和预测值由本项目提供，数据引用请使用上面的原论文。
