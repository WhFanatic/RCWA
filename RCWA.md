# RCWA



## 1. 算法概览

坐标定义：结构在 $xOy$ 平面内呈二维周期，沿纵深方向 $z$ 分层。

控制方程：归一化的 Maxwell 方程组
$$
\left\{
	\begin{aligned}
    \bold{\nabla} \times \bold{E} &= \frac{k_0}{\mu_0} \widetilde{\bold{B}} \\
    \bold{\nabla} \times \widetilde{\bold{H}} &= \frac{k_0}{\epsilon_0} \bold{D} \\
	\end{aligned}
\right.
$$
算法要点：

1. 方程离散

   - $z$ 方向离散：分层近似任意面型结构，层内沿 $z$ 方向均匀
   - $x,y$ 方向离散：$xOy$ 平面内二维 Fourier 级数展开 (结构形状由材料光学性质 $\epsilon,\mu$ 的分布表征)
     - 材料各项异性 ($\epsilon,\mu$ 为二阶张量)
     - 圆形截断
     - 卷积项 Fourier 展开
       - 生成法向矢量场
       - Laurent's / 逆规则的应用
     

   $$
   \frac1{\epsilon_0} [\bold{D}] = Q_\epsilon [\bold{E}]
   \qquad
   \frac1{\mu_0} [\widetilde{\bold{B}}] = Q_\mu [\widetilde{\bold{H}}]
   $$

2. 耦合波方程

   - 导出沿 $z$ 方向一阶微分方程组 (规模 $4N$)；
   - 根据问题特征简化方程组，升阶降维；
   - 特征分解求方程组通解 (复杂度 $O(N^3)$，计算量主要来源)；

   $$
   \frac{d}{d(k_0z)} \left[\matrix{
   	E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
   }\right] = M \left[\matrix{
   	E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
   }\right]
   \quad
   \xRightarrow[\text{\color{red}特征分解}]{\text{升阶降维}}
   \quad
   \left[\matrix{
   	E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
   }\right] = \left(\matrix{
   	W & W \\ -V & V
   }\right) \left(\matrix{
   	e^{-k_0z\Lambda} & \\ & e^{k_0z\Lambda}
   }\right) \left[\matrix{
   	C^+ \\ C^-
   }\right]
   $$

3. 定解：散射矩阵法

   - 界面切向电磁场匹配，导出散射矩阵；
   - 各层散射矩阵拼接，获得全局散射矩阵 $S^{(global)}$；

   $$
   \left[\matrix{
   	C_f^- \\ C_b^+
   }\right] = \left(\matrix{
   	S_{11}^{(i)} & S_{12}^{(i)} \\
   	S_{21}^{(i)} & S_{22}^{(i)} \\
   }\right) \left[\matrix{
   	C_f^+ \\ C_b^-
   }\right]
   \qquad
   S^{(global)} = S^{(ref)} \otimes S^{(1)} \otimes \cdots \otimes S^{(L)} \otimes S^{(trn)}
   $$

4. 获得输出

   - 各级反/透射电磁场

   - 各级衍射效率 (反/透射率)

   - Jones / Mueller 矩阵、反/透射系数幅值比和相位差

   

## 2. Maxwell 方程组

$$
\left\{
	\begin{aligned}
    \bold{\nabla} \times \bold{E} &= j\omega \bold{B} \\
    \bold{\nabla} \times \bold{H} &= -j\omega \bold{D} \\
	\end{aligned}
\right.
\quad \xRightarrow[]{
	\omega=k_0c_0=\frac{k_0}{\epsilon_0\mu_0}
}
\left\{
	\begin{aligned}
    \bold{\nabla} \times \bold{E} = \frac{k_0}{\mu_0} \left( \sqrt{-\frac{\mu_0}{\epsilon_0}} \bold{B} \right) \\
    \bold{\nabla} \times \left( \sqrt{-\frac{\mu_0}{\epsilon_0}} \bold{H} \right) = \frac{k_0}{\epsilon_0} \bold{D} \\
	\end{aligned}
\right.
\quad \xRightarrow[
	\widetilde{\bold{B}}=\sqrt{-\frac{\mu_0}{\epsilon_0}} \bold{B}
]{
	\widetilde{\bold{H}}=\sqrt{-\frac{\mu_0}{\epsilon_0}} \bold{H}
}
\left\{
	\begin{aligned}
    \bold{\nabla} \times \bold{E} &= \frac{k_0}{\mu_0} \widetilde{\bold{B}} = k_0 \overline{\overline{\mu}}_r \cdot \widetilde{\bold{H}} \\
    \bold{\nabla} \times \widetilde{\bold{H}} &= \frac{k_0}{\epsilon_0} \bold{D} = k_0 \overline{\overline{\epsilon}}_r \cdot \bold{E} \\
	\end{aligned}
\right.
$$
注：

- 消去了时间基函数 $e^{-j\omega t}$，并将时间导数所致的 $\omega$ 项用波数 $k_0$ 替代 ($k_0=\frac{\omega}{c_0}=\omega\sqrt{\epsilon_0\mu_0}$)；
- $\bold{D}=\overline{\overline{\epsilon}}\cdot\bold{E},\; \bold{B}=\overline{\overline{\mu}}\cdot\bold{H},\; \overline{\overline{\epsilon}}_r=\frac{\overline{\overline{\epsilon}}}{\epsilon_0},\; \overline{\overline{\mu}}_r=\frac{\overline{\overline{\mu}}}{\mu_0}$，其中电容率和磁导率对各向异性材料为二阶张量 $\overline{\overline{\epsilon}},\overline{\overline{\mu}}$，对各项同性材料为标量 $\epsilon,\mu$。

## 3. Fourier 展开

层内离散采用 Floquet 展开，这是 Fourier 展开的一种变体。

### 3.1 线性项展开

### 3.2 卷积项展开

考虑层内存在二维周期的任意形状，电容率/磁导率和电场/磁场分布存在二维间断。

间断处卷积项的离散需采用正确的 Fourier 展开规则才能保证较快收敛 ([Li 1996](http://opg.optica.org/josaa/abstract.cfm?URI=josaa-13-9-1870))：

- 对非同时间断 (界面上的切向电磁场分量) 应用 Laurent's 规则；
- 对互补同时间断 (界面上的法向电磁场分量) 应用逆规则。

具体方式如下。

用 $[\cdot]$ 表示 $xOy$ 平面内的离散变量，用 $[\![\cdot]\!]$ 表示离散变量的 Toeplitz 矩阵

目标是得到离散电场/磁场到离散电位移/磁感应强度的变换矩阵 $Q_\epsilon,Q_\mu$
$$
\frac1{\epsilon_0} [\bold{D}] = Q_\epsilon [\bold{E}] = \left(\matrix{
	Q_{\epsilon,xx} & Q_{\epsilon,xy} & Q_{\epsilon,xz} \\
	Q_{\epsilon,yx} & Q_{\epsilon,yy} & Q_{\epsilon,yz} \\
	Q_{\epsilon,zx} & Q_{\epsilon,zy} & Q_{\epsilon,zz} \\
}\right) \left[\matrix{
	E_x \\ E_y \\ E_z
}\right]
\qquad
\frac1{\mu_0} [\widetilde{\bold{B}}] = Q_\mu [\widetilde{\bold{H}}] = \left(\matrix{
	Q_{\mu,xx} & Q_{\mu,xy} & Q_{\mu,xz} \\
	Q_{\mu,yx} & Q_{\mu,yy} & Q_{\mu,yz} \\
	Q_{\mu,zx} & Q_{\mu,zy} & Q_{\mu,zz} \\
}\right) \left[\matrix{
	\widetilde{H}_x \\
	\widetilde{H}_y \\
	\widetilde{H}_z \\
}\right]
$$
#### 3.2.1 切向矢量场

<img src="main.assets/image-20221015191925089.png" alt="image-20221015191925089" style="zoom: 33%;" />

求出界面切向矢量场 $\bold{t}$ 和法向矢量场 $\bold{n}$
$$
\bold{n} = |\bold{n}| ( \matrix{\cos{\phi} & \sin{\phi} & 0})^T \quad
\bold{t} = |\bold{t}| (-\matrix{\sin{\phi} & \cos{\phi} & 0})^T
$$

- $\bold{t},\bold{n}$ 连续分布于整个 $xOy$ 平面内
- 在界面处，$\bold{t}$ 与界面相切，$\bold{n}$ 指向形状内法向，$\bold{n},\bold{t},\bold{e}_z$ 呈右手系
- 每一点处模值 $|\bold{t}|,|\bold{n}|$ 未必为 1，这是为了防止矢量场出现奇点

#### 3.2.2 坐标变换

磁场的处理与电场完全对称，下文仅对电场进行描述。
$$
\overbrace{
    \left(\matrix{
        D_n \\ D_t \\ D_z
    }\right)
}^{
    \left(\matrix{
        n_x & n_y & 0 \\
        t_x & t_y & 0 \\
        0 & 0 & 1 \\
    }\right) \left(\matrix{
        D_x \\ D_y \\ D_z
    }\right)
} = \underbrace{
    \left(\matrix{
        \epsilon_{nn} & \epsilon_{nt} & \epsilon_{nz} \\
        \epsilon_{tn} & \epsilon_{tt} & \epsilon_{tz} \\
        \epsilon_{zn} & \epsilon_{zt} & \epsilon_{zz} \\
    }\right)
}_{
    \left(\matrix{
        n_x & n_y & 0 \\
        t_x & t_y & 0 \\
        0 & 0 & 1 \\
    }\right) \left(\matrix{
        \epsilon_{xx} & \epsilon_{xy} & \epsilon_{xz} \\
        \epsilon_{yx} & \epsilon_{yy} & \epsilon_{yz} \\
        \epsilon_{zx} & \epsilon_{zy} & \epsilon_{zz} \\
    }\right) \left(\matrix{
        n_x & n_y & 0 \\
        t_x & t_y & 0 \\
        0 & 0 & 1 \\
    }\right)^{-1}
} \overbrace{
    \left(\matrix{
        E_n \\ E_t \\ E_z
    }\right)
}^{
    \left(\matrix{
        n_x & n_y & 0 \\
        t_x & t_y & 0 \\
        0 & 0 & 1 \\
    }\right) \left(\matrix{
        E_x \\ E_y \\ E_z
    }\right)
}
$$

可得
$$
\left(\matrix{
	D_x \\ D_y \\ D_z
}\right) = T^{-1} \left(\matrix{
    \epsilon_{nn} & \epsilon_{nt} & \epsilon_{nz} \\
    \epsilon_{tn} & \epsilon_{tt} & \epsilon_{tz} \\
    \epsilon_{zn} & \epsilon_{zt} & \epsilon_{zz} \\
}\right) T \left(\matrix{
	E_x \\ E_y \\ E_z
}\right)
\qquad
T = \left(\matrix{
    n_x & n_y & 0 \\
    t_x & t_y & 0 \\
    0 & 0 & 1 \\
}\right)
\qquad
T^{-1} = \left(\matrix{
    \frac{t_y}{|T|} & -\frac{n_y}{|T|} & 0 \\
    -\frac{t_x}{|T|} & \frac{n_x}{|T|} & 0 \\
    0 & 0 & 1 \\
}\right)
$$
其中 $T$ 的行列式 $|T| = n_xt_y-n_yt_x = |\bold{n}\times\bold{t}|=|\bold{n}||\bold{t}|$

注：由于 $|\bold{t}|,|\bold{n}|$ 未必为 1，这里的 $D_{n/t},E_{n/t}$ 分量未必是单纯的旋转变换后的分量，可能存在拉伸，但 $xyz$ 分量的表达式不受影响。

#### 3.2.3 离散表达

为求出 $\frac1{\epsilon_0} [\bold{D}] = Q_\epsilon [\bold{E}]$ 的变换矩阵 $Q_\epsilon$，离散方式有三种：

**方案一： 直接离散**

对法向分量应用逆规则，对切向分量应用 Laurent's 规则，坐标变换矩阵 $T$ 先求逆后离散
$$
\newcommand\dbrac[1]{[\![#1]\!]}
\newcommand\dbracb[1]{\left[\!\!\left[#1\right]\!\!\right]}
\epsilon_0Q_\epsilon = \dbrac{T^{-1}} \left(\matrix{
    \dbrac{\epsilon_{nn}^{-1}}^{-1} & \dbrac{\epsilon_{nt}} & \dbrac{\epsilon_{nz}} \\
    \dbrac{\epsilon_{tn}^{-1}}^{-1} & \dbrac{\epsilon_{tt}} & \dbrac{\epsilon_{tz}} \\
    \dbrac{\epsilon_{zn}^{-1}}^{-1} & \dbrac{\epsilon_{zt}} & \dbrac{\epsilon_{zz}} \\
}\right) \dbrac{T}
$$

**方案二：修正量形式**

写为纯 Laurent's 规则 + 修正量的形式
$$
\begin{split}
T^{-1} \left(\matrix{
    \epsilon_{nn} & \epsilon_{nt} & \epsilon_{nz} \\
    \epsilon_{tn} & \epsilon_{tt} & \epsilon_{tz} \\
    \epsilon_{zn} & \epsilon_{zt} & \epsilon_{zz} \\
}\right) T
&= T^{-1} \left(\matrix{
    \epsilon_{nn}-\epsilon_{nn}+(\epsilon_{nn}^{-1})^{-1} & \epsilon_{nt} & \epsilon_{nz} \\
    \epsilon_{tn}-\epsilon_{tn}+(\epsilon_{tn}^{-1})^{-1} & \epsilon_{tt} & \epsilon_{tz} \\
    \epsilon_{zn}-\epsilon_{zn}+(\epsilon_{zn}^{-1})^{-1} & \epsilon_{zt} & \epsilon_{zz} \\
}\right) T
\\
&
\begin{split}
&= \left(\matrix{
    \epsilon_{xx} & \epsilon_{xy} & \epsilon_{xz} \\
    \epsilon_{yx} & \epsilon_{yy} & \epsilon_{yz} \\
    \epsilon_{zx} & \epsilon_{zy} & \epsilon_{zz} \\
}\right)
&&- T^{-1} \left(\matrix{
    \epsilon_{nn}-(\epsilon_{nn}^{-1})^{-1} & 0 & 0 \\
    \epsilon_{tn}-(\epsilon_{tn}^{-1})^{-1} & 0 & 0 \\
    \epsilon_{zn}-(\epsilon_{zn}^{-1})^{-1} & 0 & 0 \\
}\right) T
\\
&= \left(\matrix{
    \epsilon_{xx} & \epsilon_{xy} & \epsilon_{xz} \\
    \epsilon_{yx} & \epsilon_{yy} & \epsilon_{yz} \\
    \epsilon_{zx} & \epsilon_{zy} & \epsilon_{zz} \\
}\right)
&&- \left(\epsilon_{nn}-(\epsilon_{nn}^{-1})^{-1}\right) \left(\matrix{
	\frac{n_xt_y}{|T|} & \frac{n_yt_y}{|T|} & 0 \\
	-\frac{n_xt_x}{|T|} & -\frac{n_yt_x}{|T|} & 0 \\
	0 & 0 & 0 \\
}\right)
\\
&&&- \left(\epsilon_{tn}-(\epsilon_{tn}^{-1})^{-1}\right) \left(\matrix{
	-\frac{n_xn_y}{|T|} & -\frac{n_y^2}{|T|} & 0 \\
	\frac{n_x^2}{|T|} & \frac{n_yn_x}{|T|} & 0 \\
	0 & 0 & 0 \\
}\right)
\\
&&&- \left(\epsilon_{zn}-(\epsilon_{zn}^{-1})^{-1}\right) \left(\matrix{
	0 & 0 & 0 \\
	0 & 0 & 0 \\
	n_x & n_y & 0 \\
}\right)
\end{split}
\end{split}
$$
代入 $\bold{n} = |\bold{n}| ( \matrix{\cos{\phi} & \sin{\phi} & 0})^T ,\; \bold{t} = |\bold{t}| (-\matrix{\sin{\phi} & \cos{\phi} & 0})^T$，有
$$
\newcommand\dbrac[1]{[\![#1]\!]}
\newcommand\dbracb[1]{\left[\!\!\left[#1\right]\!\!\right]}
\newcommand\dbracbb[1]{\left[\!\!\!\left[#1\right]\!\!\!\right]}
\begin{split}
\epsilon_0 Q_\epsilon = \dbracbb{\matrix{
    \epsilon_{xx} & \epsilon_{xy} & \epsilon_{xz} \\
    \epsilon_{yx} & \epsilon_{yy} & \epsilon_{yz} \\
    \epsilon_{zx} & \epsilon_{zy} & \epsilon_{zz} \\
}}
&- \left({\dbrac\epsilon_{nn}}-\dbrac{\epsilon_{nn}^{-1}}^{-1}\right) \dbracbb{\matrix{
	\cos^2{\phi} & \cos{\phi}\sin{\phi} & 0 \\
	\cos{\phi}\sin{\phi} & -\sin^2{\phi} & 0 \\
	0 & 0 & 0 \\
}}
\\
\text{(若各向同性材料则无后续两项)}
\quad
&- \left({\dbrac\epsilon_{tn}}-\dbrac{\epsilon_{tn}^{-1}}^{-1}\right) \dbracbb{\matrix{
	-\frac{|\bold{n}|}{|\bold{t}|} \cos{\phi}\sin{\phi} & -\frac{|\bold{n}|}{|\bold{t}|} \sin^2{\phi} & 0 \\
	\frac{|\bold{n}|}{|\bold{t}|} \cos^2{\phi} & \frac{|\bold{n}|}{|\bold{t}|} \cos{\phi}\sin{\phi} & 0 \\
	0 & 0 & 0 \\
}}
\\
&- \left({\dbrac\epsilon_{zn}}-\dbrac{\epsilon_{zn}^{-1}}^{-1}\right) \dbracbb{\matrix{
	0 & 0 & 0 \\
	0 & 0 & 0 \\
	|\bold{n}|\cos{\phi} & |\bold{n}|\sin{\phi} & 0 \\
}}
\end{split}
$$

**方案三：连续中间变量**

[(Popov & Nevière 2001)](https://opg.optica.org/abstract.cfm?URI=josaa-18-11-2886) 构建连续的三变量分布 $\left(\matrix{D_n & E_t & E_z}\right)^T$
$$
\left\{\begin{split}
    \left(\matrix{
        D_n \\ E_t \\ E_z
    }\right) &= A_\epsilon \left(\matrix{
        E_x \\ E_y \\ E_z
    }\right) \\
    \left(\matrix{
        E_x \\ E_y \\ E_z
    }\right) &= C_\epsilon \left(\matrix{
        D_n \\ E_t \\ E_z
    }\right)
\end{split}\right.
\qquad
\left\{\begin{split}
    A_\epsilon &= \left(\matrix{
        (\bold{n}\cdot\overline{\overline{\epsilon}})_x &
        (\bold{n}\cdot\overline{\overline{\epsilon}})_y &
        (\bold{n}\cdot\overline{\overline{\epsilon}})_z \\
        t_x & t_y & 0 \\
        0 & 0 & 1 \\
    }\right)  \\
    C_\epsilon &= A_\epsilon^{-1} = \frac1{
    	t_y (\bold{n}\cdot\overline{\overline{\epsilon}})_x - t_x (\bold{n}\cdot\overline{\overline{\epsilon}})_y
    } \left(\matrix{
        t_y &
        -(\bold{n}\cdot\overline{\overline{\epsilon}})_y &
        -t_y (\bold{n}\cdot\overline{\overline{\epsilon}})_z \\
        -t_x &
        (\bold{n}\cdot\overline{\overline{\epsilon}})_x &
        t_x (\bold{n}\cdot\overline{\overline{\epsilon}})_z \\
        0 & 0 &
        t_y (\bold{n}\cdot\overline{\overline{\epsilon}})_x - t_x (\bold{n}\cdot\overline{\overline{\epsilon}})_y \\
    }\right)
\end{split}\right.
$$

切向电场 $E_t,E_z$ 本身就是连续的，法向电位移 $D_n$ 由磁场的两个切向分量求得，因此也是连续的。用该连续三变量表出的电位移场离散直接应用 Laurent's 规则即可；同时构成该连续三变量的两组变量具有互补同时间断，应用逆规则离散。于是有
$$
\newcommand\dbrac[1]{[\![#1]\!]}
\newcommand\dbracb[1]{\left[\!\!\left[#1\right]\!\!\right]}
\begin{split}
\left(\matrix{
	D_x \\ D_y \\ D_z
}\right) = \left(\matrix{
    \epsilon_{xx} & \epsilon_{xy} & \epsilon_{xz} \\
    \epsilon_{yx} & \epsilon_{yy} & \epsilon_{yz} \\
    \epsilon_{zx} & \epsilon_{zy} & \epsilon_{zz} \\
}\right) C_\epsilon A_\epsilon \left(\matrix{
	E_x \\ E_y \\ E_z
}\right)
&\quad\Longrightarrow\quad
\left[\matrix{
	D_x \\ D_y \\ D_z
}\right] = \dbracb{\overline{\overline{\epsilon}}_r \cdot C_\epsilon} \left[\matrix{
	D_n \\ E_t \\ E_z
}\right] = \dbracb{\overline{\overline{\epsilon}}_r \cdot C_\epsilon} \dbrac{C_\epsilon}^{-1} \left[\matrix{
	E_x \\ E_y \\ E_z
}\right]
\\
&\quad\Longrightarrow\quad
Q_\epsilon = \dbracb{\overline{\overline{\epsilon}}_r \cdot C_\epsilon} \dbrac{C_\epsilon}^{-1}
\end{split}
$$

## 4. 耦合波方程

耦合波方程的导出：基于 Maxwell 方程组，$z$ 方向保留微分形式，代入离散表达，消去不含微分项 ($z$ 分量)

离散后的 Maxwell 方程为
$$
\left\{
	\begin{split}
	\bold{\nabla} \times [\bold{E}] &= \frac{k_0}{\mu_0} [\widetilde{\bold{B}}] = k_0 Q_\mu [\widetilde{\bold{H}}] \\
	\bold{\nabla} \times [\widetilde{\bold{H}}] &= \frac{k_0}{\epsilon_0} [\bold{D}] = k_0 Q_\epsilon [\bold{E}] \\
	\end{split}
\right.
\quad\Longrightarrow\quad
\left\{
	\begin{split}
	\partial_y[E_z] - \partial_z[E_y] &= (k_0/\mu_0) [\widetilde{B}_x] \\
	\partial_z[E_x] - \partial_x[E_z] &= (k_0/\mu_0) [\widetilde{B}_y] \\
	\partial_x[E_y] - \partial_y[E_x] &= (k_0/\mu_0) [\widetilde{B}_z] \\
	\partial_y[\widetilde{H}_z] - \partial_z[\widetilde{H}_y] &= (k_0/\epsilon_0) [D_x] \\
	\partial_z[\widetilde{H}_x] - \partial_x[\widetilde{H}_z] &= (k_0/\epsilon_0) [D_y] \\
	\partial_x[\widetilde{H}_y] - \partial_y[\widetilde{H}_x] &= (k_0/\epsilon_0) [D_z] \\
	\end{split}
\right.
$$
写为矩阵形式 (注意其中 $\partial_z$ 是微分算符)
$$
\left(\matrix{
	0 & 0 & 0 & 0 & -\partial_z & \partial_y \\
	0 & 0 & 0 & \partial_z & 0 & -\partial_x \\
	0 & 0 & 0 & -\partial_y & \partial_x & 0 \\
	0 & -\partial_z & \partial_y & 0 & 0 & 0 \\
	\partial_z & 0 & -\partial_x & 0 & 0 & 0 \\
	-\partial_y & \partial_x & 0 & 0 & 0 & 0 \\
}\right) \left[\matrix{
	E_x \\ E_y \\ E_z \\ \widetilde{H}_x \\ \widetilde{H}_y \\ \widetilde{H}_z
}\right] = k_0 \left(\matrix{
	Q_{\epsilon,xx} & Q_{\epsilon,xy} & Q_{\epsilon,xz} & 0 & 0 & 0 \\
	Q_{\epsilon,yx} & Q_{\epsilon,yy} & Q_{\epsilon,yz} & 0 & 0 & 0 \\
	Q_{\epsilon,zx} & Q_{\epsilon,zy} & Q_{\epsilon,zz} & 0 & 0 & 0 \\
	0 & 0 & 0 & Q_{\mu,xx} & Q_{\mu,xy} & Q_{\mu,xz} \\
	0 & 0 & 0 & Q_{\mu,yx} & Q_{\mu,yy} & Q_{\mu,yz} \\
	0 & 0 & 0 & Q_{\mu,zx} & Q_{\mu,zy} & Q_{\mu,zz} \\
}\right) \left[\matrix{
	E_x \\ E_y \\ E_z \\ \widetilde{H}_x \\ \widetilde{H}_y \\ \widetilde{H}_z
}\right]
$$
方程只在 $xOy$ 平面内离散，$z$ 方向仍保留微分形式，因此最后希望得到关于 $z$ 的微分方程组。由于关于 $E_z,\widetilde{H}_z$ 的方程分量不含对 $z$ 的微分项，因此它们与 $x,y$ 分量的关系视为已知条件 (无需求解微分方程)，可用于消去方程中的 $E_z,\widetilde{H}_z$ 项。
$$
\left\{
\begin{split}
  [E_z] &= Q_{\epsilon,zz}^{-1} \left(
    \frac1{k_0} [\partial_x\widetilde{H}_y - \partial_y\widetilde{H}_x]
    - Q_{\epsilon,zx}[E_x] - Q_{\epsilon,zy}[E_y]
  \right)
  \\
  [\widetilde{H}_z] &= Q_{\mu,zz}^{-1} \left(
    \frac1{k_0} [\partial_xE_y - \partial_yE_x]
    - Q_{\mu,zx}[\widetilde{H}_x] - Q_{\mu,zy}[\widetilde{H}_y]
  \right)
\end{split}
\right.
\\ \Longrightarrow
\left[\matrix{
	E_z \\ \widetilde{H}_z
}\right] = \left(\matrix{
	Q_{\epsilon,zz}^{-1} & \\
	& Q_{\mu,zz}^{-1} \\
}\right) \left(\matrix{
	-Q_{\epsilon,zx} &
	-Q_{\epsilon,zy} &
	-\frac{\partial_y}{k_0} &
	 \frac{\partial_x}{k_0} \\
	-\frac{\partial_y}{k_0} &
	 \frac{\partial_x}{k_0} &
	-Q_{\mu,zx} &
	-Q_{\mu,zy} \\
}\right) \left[\matrix{
	E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
}\right]
$$

代入原矩阵方程可得关于 $E_x,E_y,\widetilde{H}_x,\widetilde{H}_y$ 的一阶线性微分方程组
$$
\frac{d}{d(k_0z)} \left[\matrix{
	E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
}\right] = M \left[\matrix{
	E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
}\right]
$$

$$
M = \left( \scriptsize \matrix{
  -\frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zx} - Q_{\mu,yz} Q_{\mu,zz}^{-1} \frac{\partial_y}{k_0} &
  -\frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zy} + Q_{\mu,yz} Q_{\mu,zz}^{-1} \frac{\partial_x}{k_0} &
  -\frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1} \frac{\partial_y}{k_0} + Q_{\mu,yx} - Q_{\mu,yz} Q_{\mu,zz}^{-1}Q_{\mu,zx} &
   \frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1} \frac{\partial_x}{k_0} + Q_{\mu,yy} - Q_{\mu,yz} Q_{\mu,zz}^{-1}Q_{\mu,zy}
  \\
  -\frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zx} + Q_{\mu,xz} Q_{\mu,zz}^{-1} \frac{\partial_y}{k_0} &
  -\frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zy} - Q_{\mu,xz} Q_{\mu,zz}^{-1} \frac{\partial_x}{k_0} &
  -\frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1} \frac{\partial_y}{k_0} - Q_{\mu,xx} + Q_{\mu,xz} Q_{\mu,zz}^{-1}Q_{\mu,zx} &
   \frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1} \frac{\partial_x}{k_0} - Q_{\mu,xy} + Q_{\mu,xz} Q_{\mu,zz}^{-1}Q_{\mu,zy}
  \\
  -\frac{\partial_x}{k_0} Q_{\mu,zz}^{-1} \frac{\partial_y}{k_0} + Q_{\epsilon,yx} - Q_{\epsilon,yz} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zx} &
   \frac{\partial_x}{k_0} Q_{\mu,zz}^{-1} \frac{\partial_x}{k_0} + Q_{\epsilon,yy} - Q_{\epsilon,yz} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zy} &
  -\frac{\partial_x}{k_0} Q_{\mu,zz}^{-1}Q_{\mu,zx} - Q_{\epsilon,yz} Q_{\epsilon,zz}^{-1} \frac{\partial_y}{k_0} &
  -\frac{\partial_x}{k_0} Q_{\mu,zz}^{-1}Q_{\mu,zy} + Q_{\epsilon,yz} Q_{\epsilon,zz}^{-1} \frac{\partial_x}{k_0}
  \\
  -\frac{\partial_y}{k_0} Q_{\mu,zz}^{-1} \frac{\partial_y}{k_0} - Q_{\epsilon,xx} + Q_{\epsilon,xz} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zx} &
   \frac{\partial_y}{k_0} Q_{\mu,zz}^{-1} \frac{\partial_x}{k_0} - Q_{\epsilon,xy} + Q_{\epsilon,xz} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zy} &
  -\frac{\partial_y}{k_0} Q_{\mu,zz}^{-1}Q_{\mu,zx} + Q_{\epsilon,xz} Q_{\epsilon,zz}^{-1} \frac{\partial_y}{k_0} &
  -\frac{\partial_y}{k_0} Q_{\mu,zz}^{-1}Q_{\mu,zy} - Q_{\epsilon,xz} Q_{\epsilon,zz}^{-1} \frac{\partial_x}{k_0}
	\\
}\right)
% \left(\matrix{
%   -\frac{\partial_y}{k_0} \frac{\partial_y}{k_0} Q_{\mu,zz}^{-1} &
%    \frac{\partial_y}{k_0} \frac{\partial_x}{k_0} Q_{\mu,zz}^{-1} &
%                           - \frac{\partial_y}{k_0} Q_{\mu,zz}^{-1}Q_{\mu,zx} &
%   -\frac{\partial_z}{k_0} - \frac{\partial_y}{k_0} Q_{\mu,zz}^{-1}Q_{\mu,zy}
%   \\
%    \frac{\partial_x}{k_0} \frac{\partial_y}{k_0} Q_{\mu,zz}^{-1} &
%   -\frac{\partial_x}{k_0} \frac{\partial_x}{k_0} Q_{\mu,zz}^{-1} &
%    \frac{\partial_z}{k_0} + \frac{\partial_x}{k_0} Q_{\mu,zz}^{-1}Q_{\mu,zx} &
%                             \frac{\partial_x}{k_0} Q_{\mu,zz}^{-1}Q_{\mu,zy}
%   \\
%                           - \frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zx} &
%   -\frac{\partial_z}{k_0} - \frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zy} &
%   -\frac{\partial_y}{k_0} \frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1} &
%    \frac{\partial_y}{k_0} \frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1}
%   \\
%    \frac{\partial_z}{k_0} + \frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zx} &
%                             \frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zy} &
%    \frac{\partial_x}{k_0} \frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1} &
%   -\frac{\partial_x}{k_0} \frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1}
%   \\
% }\right) \left[\matrix{
%   E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
% }\right] = k_0 \left(\matrix{
%    Q_{\epsilon,xx} - Q_{\epsilon,xz} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zx} &
%    Q_{\epsilon,xy} - Q_{\epsilon,xz} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zy} &
%   -Q_{\epsilon,xz} \frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1} &
%    Q_{\epsilon,xz} \frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1}
%   \\
%    Q_{\epsilon,yx} - Q_{\epsilon,yz} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zx} &
%    Q_{\epsilon,yy} - Q_{\epsilon,yz} Q_{\epsilon,zz}^{-1}Q_{\epsilon,zy} &
%   -Q_{\epsilon,yz} \frac{\partial_y}{k_0} Q_{\epsilon,zz}^{-1} &
%    Q_{\epsilon,yz} \frac{\partial_x}{k_0} Q_{\epsilon,zz}^{-1}
%   \\
%   -Q_{\mu,xz} \frac{\partial_y}{k_0} Q_{\mu,zz}^{-1} &
%    Q_{\mu,xz} \frac{\partial_x}{k_0} Q_{\mu,zz}^{-1} &
%    Q_{\mu,xx} - Q_{\mu,xz} Q_{\mu,zz}^{-1}Q_{\mu,zx} &
%    Q_{\mu,xy} - Q_{\mu,xz} Q_{\mu,zz}^{-1}Q_{\mu,zy}
%   \\
%   -Q_{\mu,yz} \frac{\partial_y}{k_0} Q_{\mu,zz}^{-1} &
%    Q_{\mu,yz} \frac{\partial_x}{k_0} Q_{\mu,zz}^{-1} &
%    Q_{\mu,yx} - Q_{\mu,yz} Q_{\mu,zz}^{-1}Q_{\mu,zx} &
%    Q_{\mu,yy} - Q_{\mu,yz} Q_{\mu,zz}^{-1}Q_{\mu,zy}
%   \\
% }\right) \left[\matrix{
%   E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
% }\right]
$$

注：虽然 $\partial_x,\partial_y$ 为对角矩阵，但对角矩阵与非对角矩阵的乘积并不满足交换律

在简单情况 (例如 $\overline{\overline{\epsilon}},\overline{\overline{\mu}}$ 为标量，即材料各向同性) 下，$Q_{\epsilon/\mu,xz/yz/zx/zy}=0$，$M$ 仅副对角矩阵块非零，从而磁场和电场可以解耦，化为两个规模减半的子问题。由于后续特征分解计算量与问题规模的三次方成正比，因此解耦后计算量为原来的 1/4。

各向同性均匀薄膜的 $Q_\epsilon=\epsilon_rI,Q_\mu=\mu_rI$，其 $M$ 矩阵为
$$
M = \left(\matrix{
  0&0& -\frac{\partial_x\partial_y}{\epsilon_rk_0^2} & \frac{\partial_x^2}{\epsilon_rk_0^2}+\mu_rI \\
  0&0& -\frac{\partial_y^2}{\epsilon_rk_0^2}-\mu_rI & \frac{\partial_y\partial_x}{\epsilon_rk_0^2} \\
  -\frac{\partial_x\partial_y}{\mu_rk_0^2} & \frac{\partial_x^2}{\mu_rk_0^2}+\epsilon_rI &0&0 \\
  -\frac{\partial_y^2}{\mu_rk_0^2}-\epsilon_rI & \frac{\partial_y\partial_x}{\mu_rk_0^2} &0&0 \\
}\right)
$$

假设磁场和电场可以解耦，从而有
$$
\left\{
\begin{split}
	\frac{d}{d(k_0z)} \left[\matrix{E_x \\ E_y}\right] &= M_{eh} \left[\matrix{\widetilde{H}_x \\ \widetilde{H}_y}\right] \\
	\frac{d}{d(k_0z)} \left[\matrix{\widetilde{H}_x \\ \widetilde{H}_y}\right] &= M_{he} \left[\matrix{E_x \\ E_y}\right] \\
\end{split}
\right.
%
& \xRightarrow[]{\text{升阶降维}} &
%
\left\{
\begin{split}
	\frac{d^2}{d(k_0z)^2} \left[\matrix{E_x \\ E_y}\right] &= M_{eh}M_{he} \left[\matrix{E_x \\ E_y}\right] \\
	\left[\matrix{\widetilde{H}_x \\ \widetilde{H}_y}\right] &= M_{eh}^{-1} \frac{d}{d(k_0z)} \left[\matrix{E_x \\ E_y}\right]
\end{split}
\right.
%
\\& \xRightarrow[
	V = M_{eh}^{-1}W\Lambda = M_{he}W\Lambda^{-1} ]{
	\text{特征分解: } M_{eh}M_{he} = W\Lambda^2W^{-1} } &
%
\left[\matrix{
	E_x \\ E_y \\ \widetilde{H}_x \\ \widetilde{H}_y
}\right] = \left(\matrix{
	W & W \\ -V & V
}\right) \left(\matrix{
	e^{-k_0z\Lambda} & \\ & e^{k_0z\Lambda}
}\right) \left[\matrix{
	C^+ \\ C^-
}\right]
$$
$W,V$ 分别描述电场和磁场的特征模态，$e^{\mp k_0z\Lambda}$ 描述沿 $z$ 方向正向和反向传播的波，$c^\pm$ 描述特征模态幅值 (模态系数)

## 5. 散射矩阵法

根据 [GSolver 文档](http://www.gsolver.com/UserManual.pdf) 17.1.4 小节，上述一阶线性方程组可以通过特征分解方式求解析解，也可以通过如 5th-order Runge-Kuta 等方式求数值解，但不论从效率、准确度、稳定性而言，都是特征分解方法更优。

参考 [Rumpf (2011)](http://www.jpier.org/PIERB/pier.php?paper=11083107)

### 5.1 单层计算

散射矩阵 $S$：联系第 $i$ 层的前后界面外侧 (记为 $f,b$) 的模态系数
$$
\left[\matrix{
	C_f^- \\ C_b^+
}\right] = \left(\matrix{
	S_{11}^{(i)} & S_{12}^{(i)} \\
	S_{21}^{(i)} & S_{22}^{(i)} \\
}\right) \left[\matrix{
	C_f^+ \\ C_b^-
}\right]
$$
能量守恒决定了散射矩阵 $S$ 为酉矩阵

根据前后界面两侧的切向电磁场匹配条件可解得散射矩阵 (每一层的 $z$ 坐标都平移至原点与入射界面对齐，该平移会自动被 $C^\pm$ 吸收，只要保证对同一层平移量一致即可)
$$
\left\{
\begin{split}
    \left(\matrix{W_f & W_f \\ -V_f & V_f}\right)
    \left[\matrix{    C_f^+ \\ C_f^-     }\right]
 &= \left(\matrix{W_i & W_i \\ -V_i & V_i}\right)
    \left[\matrix{    C_i^+ \\ C_i^-     }\right]
 \\ \left(\matrix{W_b & W_b \\ -V_b & V_b}\right)
    \left[\matrix{    C_b^+ \\ C_b^-     }\right]
 &= \left(\matrix{W_i & W_i \\ -V_i & V_i}\right)
    \left(\matrix{e^{-k_0d_i\Lambda_i} & \\ & e^{k_0d_i\Lambda_i}}\right)
    \left[\matrix{    C_i^+ \\ C_i^-     }\right]
\end{split}
\right.
\quad \xRightarrow[
    A_{ij} = W_i^{-1}W_j + V_i^{-1}V_j \quad
    B_{ij} = W_i^{-1}W_j - V_i^{-1}V_j
]{\text{
	消去 $C_i^\pm$, 重组 $C_{1/2}^\pm$ 之间的关系; 令 $X_i = e^{-k_0d_i\Lambda_i}$
}}
\\\\
S^{(i)} = \left(\matrix{
	A_{if}-X_iB_{ib}A_{ib}^{-1}X_iB_{if} & \\ &
	A_{ib}-X_iB_{if}A_{if}^{-1}X_iB_{ib} \\
}\right)^{-1} \left(\matrix{
	X_iB_{ib}A_{ib}^{-1}X_iA_{if}-B_{if} & 
	A_{ib}-B_{ib}A_{ib}^{-1}B_{ib} \\
	A_{if}-B_{if}A_{if}^{-1}B_{if} &
	X_iB_{if}A_{if}^{-1}X_iA_{ib}-B_{ib} \\
}\right)
%= \left(\matrix{
%	\frac{X_iB_{i2}A_{i2}^{-1}X_iA_{i1}-B_{i1}}{A_{i1}-X_iB_{i2}A_{i2}^{-1}X_iB_{i1}} & 
%	\frac{A_{i2}-B_{i2}A_{i2}^{-1}B_{i2}}{A_{i1}-X_iB_{i2}A_{i2}^{-1}X_iB_{i1}} \\
%	\frac{A_{i1}-B_{i1}A_{i1}^{-1}B_{i1}}{A_{i2}-X_iB_{i1}A_{i1}^{-1}X_iB_{i2}} &
%	\frac{X_iB_{i1}A_{i1}^{-1}X_iA_{i2}-B_{i2}}{A_{i2}-X_iB_{i1}A_{i1}^{-1}X_iB_{i2}} \\
%}\right)
$$
为了使每一层的计算独立于其前后层的参数，假想相邻层之间都存在厚度为 0 的真空层，从而每一层的前后界面外侧均为真空层特征模态 $W_f=W_b=W_{vac},V_f=V_b=V_{vac}$，从而散射矩阵为

$$
S: \left\{
\begin{split}
	S_{11}^{(i)} = S_{22}^{(i)} &= (A_i-X_iB_iA_i^{-1}X_iB_i)^{-1} (X_iB_iA_i^{-1}X_iA_i-B_i) \\
	S_{12}^{(i)} = S_{21}^{(i)} &= (A_i-X_iB_iA_i^{-1}X_iB_i)^{-1} X_i (A_i-B_iA_i^{-1}B_i) \\
\end{split}
\right.
\quad where \quad
\begin{split}
    X_i &= e^{-k_0d_i\Lambda_i} \\
    A_i &= W_i^{-1}W_{vac} + V_i^{-1}V_{vac} \\
    B_i &= W_i^{-1}W_{vac} - V_i^{-1}V_{vac} \\
\end{split}
$$
真空层中各矩阵如下
$$
M_{eh}^{(vac)} = \left(\matrix{
	-\frac{\partial_x\partial_y}{k_0^2} &
	\frac{\partial_x^2}{k_0^2}+I \\
	-\frac{\partial_y^2}{k_0^2}-I &
	\frac{\partial_y\partial_x}{k_0^2}
}\right) \quad
M_{he}^{(vac)} = \left(\matrix{
	-\frac{\partial_x\partial_y}{k_0^2} &
	\frac{\partial_x^2}{k_0^2}+I \\
	-\frac{\partial_y^2}{k_0^2}-I &
	\frac{\partial_y\partial_x}{k_0^2}
}\right) \quad
M_{eh}^{(vac)}M_{he}^{(vac)} = -\left(I+\frac{\partial_x^2+\partial_y^2}{k_0^2}\right)
\\
W_{vac}=I
\qquad
\Lambda_{vac} = j\sqrt{I+\frac{\partial_x^2+\partial_y^2}{k_0^2}}
\qquad
V_{vac} = M_{he}^{(vac)}W_{vac}\Lambda_{vac}^{-1}
        = -j M_{he}^{(vac)} \left(I+\frac{\partial_x^2+\partial_y^2}{k_0^2}\right)^{-\frac12}
$$
对于入/透射区的模态系数，假想入/透射界面上存在与入/透射区同材料的零厚度层，其一侧为真空 (零厚度层)，另一侧为入/透射区材料，对该假想层求散射矩阵 $S^{(ref)},S^{(trn)}$，即得入/透射区模态系数与内部模态系数的关系。注意，由于假想层的前后为不同材料层，因此矩阵 $S^{(ref)},S^{(trn)}$ 未必对称。

### 5.2 多层计算

Redheffer 积：相邻层的散射矩阵拼接
$$
S^{(ij)} = S^{(i)} \otimes S^{(j)} = \left(\matrix{
	S_{11}^{(i)}+S_{12}^{(i)} \left(I-S_{11}^{(j)}S_{22}^{(i)}\right)^{-1} S_{11}^{(j)}S_{21}^{(i)} &
	S_{12}^{(i)} \left(I-S_{11}^{(j)}S_{22}^{(i)}\right)^{-1} S_{12}^{(j)} \\
	S_{21}^{(j)} \left(I-S_{22}^{(i)}S_{11}^{(j)}\right)^{-1} S_{21}^{(i)} &
	S_{22}^{(j)}+S_{21}^{(j)} \left(I-S_{22}^{(i)}S_{11}^{(j)}\right)^{-1} S_{22}^{(i)}S_{12}^{(j)} \\
}\right)
$$
- Redheffer 积不满足交换律，但满足结合律；

- Redheffer 积的推导过程很直观，就是将中间公共模态系数消去，得到外层模态系数之间的关系。


全局散射矩阵
$$
S^{(global)} = S^{(ref)} \otimes S^{(1)} \otimes \cdots \otimes S^{(L)} \otimes S^{(trn)}
$$

| 第 $i$ 层的散射矩阵原理示意                                  | 全局散射矩阵拼接示意                                         |
| ------------------------------------------------------------ | ------------------------------------------------------------ |
| <img src="main.assets/image-20221006160833148.png" alt="image-20221006160833148" style="zoom:50%;" /> | <img src="main.assets/image-20221006160859680.png" alt="image-20221006160859680"  /> |
| [Rumpf (2011)](http://www.jpier.org/PIERB/pier.php?paper=11083107) Fig.3 | [Rumpf (2011)](http://www.jpier.org/PIERB/pier.php?paper=11083107) Fig.6 |



散射矩阵算法流程

1. 求真空的特征模态 $W_{vac},V_{vac}$；
2. 初始化全局散射矩阵为真空散射矩阵：$S^{(global)}=I$；
3. 依次求解每一层的散射矩阵 $S^{(i)}$，并用 Redheffer 积将其乘入全局散射矩阵；若样品存在纵向周期性，可对周期单元散射矩阵采用倍增算法 (分而治之)；
4. 求入射区和透射区的散射矩阵 $S^{(ref)},S^{(trn)}$，并乘入全局散射矩阵。



求入射和透射场
$$
\left[\matrix{E_x\\E_y}\right] = W (e^{-k_0z\Lambda}C^+ + e^{k_0z\Lambda}C^-)
\;\;\xRightarrow[
	d_{ref}=0
]{
	d_{trn}=0
}
\left\{ \small
	\begin{split}
	\left[\matrix{E_{inc,x}\\E_{inc,y}}\right] &= W_{ref} C_{inc} \\
	\left[\matrix{E_{ref,x}\\E_{ref,y}}\right] &= W_{ref} C_{ref} \\
	\left[\matrix{E_{trn,x}\\E_{trn,y}}\right] &= W_{trn} C_{trn} \\
	\end{split}
\right.
\;\;\xRightarrow[
	\Rightarrow
    \left\{
    	\begin{split}
        C_{ref} = S_{11}^{(global)} C_{inc} \\
        C_{trn} = S_{21}^{(global)} C_{inc} \\
    	\end{split}
    \right.
]{
    \left[\matrix{C_{ref}\\C_{trn}}\right] = S^{(global)} \left[\matrix{C_{inc}\\0}\right]
}
\left\{
  \begin{split}
  \left[\matrix{E_{ref,x}\\E_{ref,y}}\right]
	&= W_{ref}S_{11}^{(global)}W_{ref}^{-1} \left[\matrix{E_{inc,x}\\E_{inc,y}}\right] \\
  \left[\matrix{E_{trn,x}\\E_{trn,y}}\right]
	&= W_{trn}S_{21}^{(global)}W_{trn}^{-1} \left[\matrix{E_{inc,x}\\E_{inc,y}}\right] \\
  \end{split}
\right.
$$

## 6. 获得输出

## 7. 附: 层内离散的差分法

差分格式

Floquet BC 的应用

如何恢复衍射级？






关键尺寸测量

- 扫描电子显微镜 (SEM):

  - 关键尺寸扫描电镜 (CD-SEM)：非破坏，二维俯视图；

  - 横截面扫描电镜 (XSEM)：破坏式，提供三维信息；

- 透射电子显微镜 (TEM)：高精度 (gold-standard)，破坏式，耗时长，吞吐量低；

- 原子力显微镜 (AFM)：接触式

- 光学测量：速度快，成本低，非接触，非破坏

  - 基于光学成像的光学测量：微米级以上的尺寸；
  - 基于光学散射的光学测量 (OCD)
    - 基于椭偏 (光偏振状态的改变) 测量
      - 设备：椭偏仪
      - 物理原理：电磁学 (Maxwell 方程组)



计算电磁学 (CEM)：利用计算机数值求解 Maxwell 方程组，获得电磁场分布，从而计算器件/结构的性能/参数等。

方法

- 积分型：针对积分形式的 Maxwell 方程组进行求解
  - 矩方法
- 微分型：针对微分形式的 Maxwell 方程组进行求解
  - 时域有限差分 (TDFD)
  - 频域有限差分 (FDFD)
- 特征分解：
  - Method of lines (MOL)
  - 严格耦合波分析 (RCWA)：尤其适用分层周期结构
