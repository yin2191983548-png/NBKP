NBKP 是一个基于 R 语言开发的包，它在现有的 Beta 核过程模型（BKP）基础上进行拓展，新增了负二项响应（Negative Binomial Response）的支持，专门用于处理存在过度离散（overdispersion）的计数型数据建模。
本项目复刻并改进了 Zhao et al. (2025) 提出的 BKP 框架，将模型应用场景从二项分布拓展到更通用的负二项分布，提升了对实际数据的适配性。
📦 安装方法
r
运行
install.packages("devtools")
devtools::install_github("yin2191983548-png/NBKP")
library(NBKP)
🔧 核心功能与函数
表格
函数名	        功能说明
fit_NBKP()	核心函数，拟合负二项 Beta 核过程模型
predict.NBKP()	基于拟合模型进行预测
simulate.NBKP()	生成模型模拟数据
plot.NBKP()	模型结果可视化
summary.NBKP()	输出模型拟合结果摘要
kernel_matrix()	计算核矩阵
get_prior()	设置模型先验分布
loss_fun()	模型损失函数
📊 快速上手示例
r
运行
1. 加载包
library(NBKP)

2. 准备数据（示例）
set.seed(123)
n <- 100
x <- seq(0, 1, length.out = n)
y <- rnbinom(n, mu = exp(2*x), size = 5)

3. 拟合模型
fit <- fit_NBKP(y = y, x = x)

4. 查看结果
summary(fit)
plot(fit)

5. 预测新数据
new_x <- seq(0, 1, length.out = 200)
pred <- predict(fit, newdata = new_x)
👥 项目成员
Xueqin Li：核心代码开发，负责R目录下所有模型、核函数、拟合预测函数编写
Xingyue Fa：R包架构搭建、DESCRIPTION配置、全部函数roxygen2注释及man帮助文档生成
Yi Zhuo：制作模拟生物统计数据、编写包示例案例与测试运行脚本
Shanqing Yin：整合所有人代码、全局包检查排错，撰写课程项目正式说明文档

📄 许可证
本项目基于 GPL (>= 3) 许可证开源。
