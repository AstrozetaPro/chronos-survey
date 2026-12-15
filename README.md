# Chronos Survey

在自己的电脑上，从历史巡天曝光中寻找移动天体。Chronos-M 工作台把同一片天区的多次观测分组，在图像中提取点源、连接短轨迹，再查询已知天体。对值得复查的候选，程序会搜索发现时间前后的曝光，同时保留独立盲搜任务。

**实验性科研工具 · v0.1.0**　中文界面，Python + C++17，本机运行。无需 GPT、OpenAI API 或付费推理服务。此版本以 macOS 为测试平台。

## 快速开始

准备 Python 3.9–3.12（实测 3.9）、带 RTree 的 SQLite、curl 和 clang++。macOS 缺少编译器时可运行 `xcode-select --install`。把项目解压到有写权限的目录，在该目录打开终端。

```sh
python3 -m venv work/env
work/env/bin/python -m pip install -r requirements.txt
work/env/bin/python -B outputs/Chronos-M/server.py
```

打开 [本地工作台](http://127.0.0.1:18736)。完成依赖安装后，macOS 也可双击 `启动巡天.command` 在后台启动服务。请只在可信的本机环境使用，不要将端口转发到公网。

1. 首次启动会建立本地索引，预置 ZTF 792 天区的 15 组、191 个公开产品编号。程序处于等待状态，不会主动下载巡天图像。
2. 建议先选「运行 1 组」。仅测速也会读取少量远程数据。启动后会测速、检索新天区并更新队列。组数限制按完成组数计算，失败或速度不足时可能尝试多组。
3. 盲搜和追踪使用不同速度门槛。多次失败的线路本轮会暂缓。慢速高价值组可在「待确认」手动放行。若完成 0 组，请查看线路测速、暂缓、失败和剩余磁盘空间。
4. 暂停时请等待当前步骤保存进度。关闭网页不会停止后台工作进程。若需停止前台服务，先在页面暂停并确认任务已停，再回到启动服务的终端按 Ctrl+C。

## 需要多少空间

启动下载前至少预留 **15 GiB**，另需本组曝光和中间文件的空间。单组数据可能达到数 GiB，请留意流量和磁盘用量。程序按组处理并清理符合条件的原图，保留候选资料、索引和部分续传文件。请使用独立的项目目录，勿将个人观测原件放入自动管理的目录。

| 相对路径 | 内容 |
| --- | --- |
| `outputs/Chronos-M/data/` | 曝光索引、巡天缓存和图像 |
| `outputs/Chronos-M/results/` | 分组结果与摘要 |
| `outputs/Chronos-M/review.json` | 待复核轨迹及位置测量 |
| `outputs/Chronos-M/extended-arcs.json` | 有新增证据时保存延伸记录 |
| `work/chronos-m/` | 运行状态、断点、日志、编译产物 |

## 数据与科学边界

代码包含 ZTF、Pan-STARRS1、CFHT、DECam、Mosaic、SDSS、VISTA、VST、2MASS 等档案的查询或图像适配。每轮按预算检索部分天区，测速覆盖当前已索引且有可用样本的线路。不同档案的公开范围、取图方式和可用性不同，接口变动可能导致部分数据源不可用。

- 预置编号来自 [国家天文科学数据中心 ZTF 公开镜像](https://casdc.china-vo.org/mirror/ZTF-images-field-792/)。包内不含原始曝光。已知移动天体匹配使用 [SkyBoT](https://ssp.imcce.fr/webservices/skybot/)。使用图像、目录或发表成果时，请分别遵守数据提供方的访问、引用和致谢要求。
- Subaru HSC-SSP 需要使用者自己的授权账号。默认关闭，可选本次终端输入，或在 macOS 通过 `设置HSC账号.command` 保存到系统钥匙串或移除。提交问题时请先检查日志和截图，避免泄露凭据、私人路径和未发表候选。
- 运行时会向相关档案发送天区、时间窗、曝光编号等查询。短弧外推有较大不确定性。未匹配已知目标、跨夜关联或拟合残差较小，均不足以确认新发现。请检查原图、坏像素、拖线、背景污染、测时和天体测量，并用独立观测与最新星历复核。
- 首版未验证 Windows 原生环境。程序依赖 POSIX 文件锁，HSC 钥匙串及双击脚本依赖 macOS。

## 离线测试

```sh
work/env/bin/python -B tests/run.py
```

测试使用临时目录、本地回环 HTTP 服务、合成图像和离线样本。覆盖首次启动、C++ 编译、部分档案解析、暂停续传、慢速线路、失败隔离和存储保护。各巡天在线服务及真实候选识别率需要另行验证。

## English

Chronos Survey is an experimental local workbench for archival moving-object searches. It groups exposures, links detections, checks known objects and schedules follow-up searches on both sides of a short arc. No GPT API key is required. The UI is in Chinese. Use the three setup commands above on macOS, open localhost on port 18736 and choose one group (运行 1 组) for a first run. Survey downloads begin only on user action. Keep at least 15 GiB free in addition to working space. Candidates require independent validation. Respect each archive’s access and citation terms.

## 许可 / License

本项目代码和文档采用 [MIT License](LICENSE)。第三方巡天数据和服务遵循各自的使用条款。The MIT license covers this software and its documentation. Third-party data and services retain their own terms.
