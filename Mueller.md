# 电磁波的偏振

## 1. 基本定律

**平面波**

在任一瞬时，物理场量 (标/矢/张量) 在与一固定方向 (传播方向) 垂直的平面上为常量。

$$
\mathbf{E}(\mathbf{r},t) = Re\left[ \mathbf{e}(t) \cdot e^{i\mathbf{k}\cdot\mathbf{r}} \right]
$$

- 横波：振动方向与传播方向垂直 ($\mathbf{e}\cdot\mathbf{k}=0$)；

- 纵波：振动方向与传播方向平行 ($\mathbf{e}\times\mathbf{k}=0$)。

电磁波是横波，在衍射问题中，包含 s 和 p 分量

- s (senkrecht) 分量：垂直于入射平面；
- p (paralelle) 分量：处于入射平面内。

**Malus 定律**

$$
I(\theta) = I_0\cos^2{\theta}
$$

- $I_0/I$: 入/透射线偏振光的光强；
- $\theta$: 入射线偏振光的偏振方向与起偏器 (polarizer) 轴线的夹角。

**Brewster 定律**

$$
\theta_B=\arctan{\frac{n_2}{n_1}}
$$

- $n_1/n_2$: 入/折射介质的折射率；
- $\theta_B$: 布儒斯特角，非偏振光以该角度入射时，仅 s 偏振的线偏振光被反射（原理是，折射光与反射光垂直，引起折射光的电荷振动方向中只有 s 偏振的分量能对反射光产生贡献）。

**Fresnel (菲涅尔) 波动理论**

电磁场的时空分布为波动方程的解，具有正弦形式。

偏振态电磁波的 s 和 p 分量分别具有以下场分布 (沿 $z$ 方向传播)

$$
\left\{
  \begin{split}
    E_x(z,t) &= E_{0x}\cos{(k_xz-\omega_x t+\delta_x)} \\
    E_y(z,t) &= E_{0y}\cos{(k_yz-\omega_y t+\delta_y)}
  \end{split}
\right.
$$

注：$kz-\omega t$ 在有的地方也定义为 $\omega t-kz$。

**Fresnel 方程**

xxx

## 2. 光的偏振

### 2.1 偏振状态

沿 $z$ 方向传播的横波具有以下形式

$$
\begin{alignat}{2}
  \mathbf{E}(z,t) = \left[\matrix{E_x(z,t)\\E_y(z,t)\\0}\right]
  &= Re\left\{\left[\matrix{
    E_{0x}e^{i(k_xz-\omega_xt+\delta_x)} \\
    E_{0y}e^{i(k_yz-\omega_yt+\delta_y)} \\
    0
  }\right]\right\} &&\\
  &= Re\left\{
    \left[\matrix{
      E_{0x}e^{i(k_xz+\delta_x)} \\
      E_{0y}e^{i(k_yz+\delta_y)} \\
      0
    }\right] e^{-i\omega t}
  \right\} \quad &&\text{频率来自光源本征扰动, } \omega_x=\omega_y=\omega \\
  &= Re\left\{
    \left[\matrix{
      E_{0x}e^{i\delta_x} \\
      E_{0y}e^{i\delta_y} \\
      0
    }\right] e^{i(kz-\omega t)}
  \right\} \quad &&\text{不考虑双折射介质中的传播, } k_x=k_y=k \\
  &= Re\left\{
  	\left[\matrix{
  		\color{red}{E_{0x}} \\
  		\color{red}{E_{0y}e^{i\delta}} \\
  		0
  	}\right] e^{i(kz-\omega t+\delta_x)}
  \right\} \quad &&\text{令 } \delta=\delta_y-\delta_x\;\;(0<\delta<2\pi)
\end{alignat}
$$

红色部分即为偏振状态，可用 3 个物理量描述

1. 光强：$I=E_{0x}^2+E_{0y}^2$；
2. 振幅比：$\alpha=\arctan{\frac{E_{0y}}{E_{0x}}}$，$\cos{\alpha}=\frac{E_{0x}}{\sqrt{I}},\;\sin{\alpha}=\frac{E_{0y}}{\sqrt{I}}$；
3. 相位差：$\delta$。

注：

- 整体相位 $\delta_x$ 不属于偏振信息，因此不体现在偏振状态中；
- 三个实数 $(E_{0x},E_{0y},\delta)$ 或 $(I,\alpha,\delta)$ 确定一个偏振状态。

### 2.2 偏振椭圆

三个实数确定一个中心在原点的椭圆，电场的两分量满足椭圆关系

$$
\left(\frac{E_x}{E_{0x}}\right)^2 + \left(\frac{E_y}{E_{0y}}\right)^2 - \frac{2E_xE_y}{E_{0x}E_{0y}}\cos{\delta} = \sin^2{\delta}
$$

描述椭圆的两组几何参数


| 转动不变量                                                   | 物理意义              | 转动变化量                                                   | 物理意义                                                     |
| ------------------------------------------------------------ | --------------------- | ------------------------------------------------------------ | ------------------------------------------------------------ |
| $\tan{2\psi}=\tan{2\alpha}\cos{\delta},\;\;\psi\in\left[0,\pi\right]$ | 倾角 $\psi$           | $\cos{2\alpha}=\cos{2\chi}\cos{2\psi},\;\;\alpha\in\left[0,\frac{\pi}2\right]$ | 衡量偏振分量幅值之比 $\alpha=\arctan{\frac{E_{0y}}{E_{0x}}}$ |
| $\sin{2\chi}=\sin{2\alpha}\sin{\delta},\;\;\chi\in\left[-\frac{\pi}4,\frac{\pi}4\right]$ | 展弦比 $1/\tan{\chi}$ | $\tan\delta=\tan{2\chi}/\sin{2\psi},\;\;\delta\in\left(0,2\pi\right)$ | 两偏振分量的相位差 $\delta$                                  |

<img src="main.assets\两种椭圆描述下的偏振态定义.PNG" alt="两种椭圆描述下的偏振态定义" style="zoom:50%;" />

图源 [Fujiwara (2007)](https://books.google.com.hk/books?hl=zh-CN&lr=&id=tTMn0NKcpjsC&oi=fnd&pg=PR7&dq=spectroscopic+ellipsometry+principles+and+applications&ots=NsTTviOTuN&sig=ac6pH1jEvaonv9Pwc-bZe0-TRVM&redir_esc=y&hl=zh-CN&sourceid=cndr#v=onepage&q=spectroscopic%20ellipsometry%20principles%20and%20applications&f=false) page 73.

图中符号与本文档对应关系为 $\theta\rightarrow\psi,\;\varepsilon\rightarrow\chi,\;\Psi\rightarrow90^\circ-\alpha,\;\Delta\rightarrow-\delta$.

注：椭圆的大小由光强 $I$ 描述

另参考维基百科和李鹏程博士论文。

## 2. Jones 运算

### 2.1 Jones 矢量

复矢量，描述偏振态

$$
\mathbf{e} = \left[\matrix{
	E_{0x} \\
	E_{0y}e^{i\delta}
}\right] = \sqrt{I} \left[\matrix{
	\cos{\alpha} \\
	e^{i\delta}\sin{\alpha}
}\right]
$$

### 2.2 Jones 矩阵

复矩阵，描述偏振状态的改变

$$
\mathbf{e}_{out} = \left[\matrix{
	J_{00} & J_{01} \\
	J_{10} & J_{11} \\
}\right] \mathbf{e}_{in} = \mathbf{J} \mathbf{e}_{in}
$$

### 2.3 相干矩阵

纯偏振光 $\delta$ 为常数，半偏振光 $\delta$ 为随机变量

Jones 矢量只能描述纯偏振光，而相干矩阵可描述半偏振光

$$
\mathbf{C}
= \left<\mathbf{e}\mathbf{e}^H\right>
= \left[\matrix{
	E_{0x}^2 & E_{0x}E_{0y}\left<e^{-i\delta}\right> \\
	E_{0x}E_{0y}\left<e^{i\delta}\right> & E_{0y}^2 \\
}\right]
$$

光强 $I=tr\mathbf{C}$。

## 3. Mueller 运算

### 3.1 Stokes 参数

参考 [Fujiwara (2007)](https://books.google.com.hk/books?hl=zh-CN&lr=&id=tTMn0NKcpjsC&oi=fnd&pg=PR7&dq=spectroscopic+ellipsometry+principles+and+applications&ots=NsTTviOTuN&sig=ac6pH1jEvaonv9Pwc-bZe0-TRVM&redir_esc=y&hl=zh-CN&sourceid=cndr#v=onepage&q=spectroscopic%20ellipsometry%20principles%20and%20applications&f=false) 3.4 节



描述半偏振状态的一组参数 $\mathbf{S}=\left[\matrix{S_0,S_1,S_2,S_3}\right]$：

- 除三个确定具体偏振状态的参数外，增加偏振度 (degree of polarization, DOP) $\mathscr{P}=\frac1{S_0}\sqrt{S_1^2+S_2^2+S_3^2}\;\;(0\le\mathscr{P}\le1)$ 描述偏振态光强占比。



**Stokes 参数的多种定义**

| 分量  | 定义 1: 光强                                                 | 定义 2: 椭圆转动不变量                                       | 定义 3: 椭圆转动变化量                                       | 定义 4: 电场矢量 (对纯偏振光 ($\mathscr{P}=1$) 而言)         |
| ----- | ------------------------------------------------------------ | ------------------------------------------------------------ | ------------------------------------------------------------ | ------------------------------------------------------------ |
| $S_0$ | $I_x+I_y$                                                    | $I$                                                          | $I$                                                          | $E_{0x}^2+E_{0y}^2=E_xE_x^*+E_yE_y^*$                        |
| $S_1$ | $I_x-I_y$                                                    | $I\mathscr{P}\cos{2\chi}\cos{2\psi}$                         | $I\mathscr{P}\cos{2\alpha}$                                  | $E_{0x}^2-E_{0y}^2=E_xE_x^*-E_yE_y^*$                        |
| $S_2$ | $I_{+45^\circ}-I_{-45^\circ}$                                | $I\mathscr{P}\cos{2\chi}\sin{2\psi}$                         | $I\mathscr{P}\sin{2\alpha}\cos\delta$                        | $2E_{0x}E_{0y}\cos\delta=E_xE_y^*+E_x^*E_y=2Re\{E_x^*E_y\}$  |
| $S_3$ | $I_R-I_L$                                                    | $I\mathscr{P}\sin{2\chi}$                                    | $I\mathscr{P}\sin{2\alpha}\sin\delta$                        | $2E_{0x}E_{0y}\sin\delta=i\left(E_xE_y^*-E_x^*E_y\right)=2Im\{E_x^*E_y\}$ |
|       | <img src="main.assets\光强定义的Stokes参数.PNG" alt="光强定义的Stokes参数" style="zoom:50%;" /> | [<img src="main.assets\Poincare_sphere.png" alt="Poincare_sphere" style="zoom: 33%;" />](https://en.wikipedia.org/wiki/File:Poincar%C3%A9_sphere.svg)<img src="main.assets\Poincare_sphere_2.png" alt="image-20220412182200738"  /> | <img src="main.assets\Stokes2Cartesian.png" alt="image-20220414105924145"  /> |                                                              |
|       | Stokes 参数可表示为偏振成分光强组合。图源 [Fujiwara (2007)](https://books.google.com.hk/books?hl=zh-CN&lr=&id=tTMn0NKcpjsC&oi=fnd&pg=PR7&dq=spectroscopic+ellipsometry+principles+and+applications&ots=NsTTviOTuN&sig=ac6pH1jEvaonv9Pwc-bZe0-TRVM&redir_esc=y&hl=zh-CN&sourceid=cndr#v=onepage&q=spectroscopic%20ellipsometry%20principles%20and%20applications&f=false) Fig. 3.16. | Stokes 参数可一一映射为 Poincare (庞加莱) 球面上 (纯偏振) 或球体内 (半偏振) 点的笛卡尔坐标 |                                                              |                                                              |

注：一些换算关系

$$
\left\{
    \begin{split}
    	2\psi &= \arctan{\frac{S_2}{S_1}} \\
    	2\chi &= \arctan{\frac{S_3}{\sqrt{S_1^2+S_2^2}}}
    \end{split}
\right.\qquad
\left\{
    \begin{split}
        2\alpha &= \arccos{\frac{S_1}{\sqrt{S_1^2+S_2^2+S_3^2}}} \\
        \delta &= \arctan{\frac{S_3}{S_2}}
    \end{split}
\right.\qquad
\left\{
    \begin{split}
        \tan{2\alpha} &= \frac{2E_{0x}E_{0y}}{E_{0x}^2-E_{0y}^2} \\
        \sin{2\alpha} &= \frac{2E_{0x}E_{0y}}{E_{0x}^2+E_{0y}^2} \\
        \cos{2\alpha} &= \frac{E_{0x}^2-E_{0y}^2}{E_{0x}^2+E_{0y}^2}
    \end{split}
\right.
$$

### 3.2 Mueller 矩阵

描述光的不同偏振状态之间的变换关系

$$
\mathbf{S}_{out}=\mathbf{M}\mathbf{S}_{in}=\left[\matrix{
	m_{00} & m_{01} & m_{02} & m_{03} \\
	m_{10} & m_{11} & m_{12} & m_{13} \\
	m_{20} & m_{21} & m_{22} & m_{23} \\
	m_{30} & m_{31} & m_{32} & m_{33} \\
}\right] \mathbf{S}_{in}
$$

注：Stokes 参数一般采用 0-based 下标，因此本文档中 Mueller 矩阵、Jones 矩阵的下标也统一用 0-based。



退偏指数 (depolarization index, DI)：非退偏 $DI=1$，完全退偏 $DI=0$

$$
DI
=\sqrt{\frac{\left(\sum_{i,j}m_{ij}^2\right)-m_{00}^2}{3m_{00}^2}}
=\sqrt{\frac13\left(\frac{||\mathbf{M}||_F^2}{m_{00}^2}-1\right)}
\in [0,1]
$$

若无退偏 ($DI=1$)，则 Jones 矩阵和 Mueller 矩阵关系为

$$
\mathbf{M} = \mathbf{U}(\mathbf{J}\otimes\mathbf{J}^*)\mathbf{U}^{-1} \qquad
\mathbf{U} = \frac1{\sqrt{2}} \left[\matrix{
	1 & 0 & 0 & 1 \\
	1 & 0 & 0 & -1 \\
	0 & 1 & 1 & 0 \\
	0 & j & -j & 0 \\
}\right]
\newline
\mathbf{M} = \left[\matrix{
	\frac12 \left( |J_{00}|^2 + |J_{11}|^2 + |J_{01}|^2 + |J_{10}|^2 \right) &
	\frac12 \left( |J_{00}|^2 - |J_{11}|^2 - |J_{01}|^2 + |J_{10}|^2 \right) &
	Re \left( J_{00}^*J_{01} + J_{10}^*J_{11} \right) &
	-Im\left( J_{00}^*J_{01} + J_{10}^*J_{11} \right) \\
	\frac12 \left( |J_{00}|^2 - |J_{11}|^2 + |J_{01}|^2 - |J_{10}|^2 \right) &
	\frac12 \left( |J_{00}|^2 + |J_{11}|^2 - |J_{01}|^2 - |J_{10}|^2 \right) &
	Re \left( J_{00}^*J_{01} - J_{10}^*J_{11} \right) &
	Im \left(-J_{00}^*J_{01} + J_{10}^*J_{11} \right) \\
	Re \left( J_{00}^*J_{10} + J_{01}^*J_{11} \right) &
	Re \left( J_{00}^*J_{10} - J_{01}^*J_{11} \right) &
	Re \left( J_{00}^*J_{11} + J_{01}^*J_{10} \right) &
	Im \left(-J_{00}^*J_{11} + J_{01}^*J_{10} \right) \\
	Im \left( J_{00}^*J_{10} + J_{01}^*J_{11} \right) &
	Im \left( J_{00}^*J_{10} - J_{01}^*J_{11} \right) &
	Im \left( J_{00}^*J_{11} + J_{01}^*J_{10} \right) &
	Re \left( J_{00}^*J_{11} - J_{01}^*J_{10} \right) \\	
}\right]
$$

典型光学元件的 Jones 和 Mueller 矩阵

<img src="main.assets\典型JonesMueller矩阵.PNG" alt="典型JonesMueller矩阵" style="zoom: 50%;" />

图源 [Fujiwara (2007)](https://books.google.com.hk/books?hl=zh-CN&lr=&id=tTMn0NKcpjsC&oi=fnd&pg=PR7&dq=spectroscopic+ellipsometry+principles+and+applications&ots=NsTTviOTuN&sig=ac6pH1jEvaonv9Pwc-bZe0-TRVM&redir_esc=y&hl=zh-CN&sourceid=cndr#v=onepage&q=spectroscopic%20ellipsometry%20principles%20and%20applications&f=false) page 67.



微分 Mueller 矩阵 (differential Mueller matrix, DMM)

$$
\mathbf{L} = \ln{\mathbf{M}}
$$

可以用最少的独立参数描述对应的 Mueller 矩阵所表征的偏振状态变化。

## 4. Mueller 矩阵的性质

### 4.1 非退偏介质

非退偏的 Mueller 矩阵有 7 个独立参数，其微分矩阵为

$$
\mathbf{L} = \left[\matrix{
	l_{00} & l_{01} & l_{02} & l_{03} \\
	l_{01} & l_{00} & l_{12} & l_{13} \\
	l_{02} & -l_{12} & l_{00} & l_{23} \\
	l_{03} & -l_{13} & -l_{23} & l_{00} \\
}\right]
$$

其中

- $l_{00}$ 表征各向同性吸收，对于归一化 Mueller 矩阵，不能反映吸收率，$l_{00}=0$，此时就只有 6 个独立参数；
- $l_{01},l_{23}$ 描述 $S_1$ 的变化，$l_{02},l_{13}$ 描述 $S_2$ 的变化，$l_{03},l_{12}$ 描述 $S_3$ 的变化。



**一些经验对称性**

非退偏各向异性样品反射的归一化 Mueller 矩阵可归纳为 5 种对称性形式 ([Arteaga 2014](https://linkinghub.elsevier.com/retrieve/pii/S0040609013017124))

<img src="main.assets/image-20220915225804244.png" alt="image-20220915225804244" style="zoom: 50%;" />

其中

- A 也是各向同性样品非退偏反射的 Mueller 矩阵形式，含 2 个独立参数；
- E 是非退偏反射的最一般形式，没有对称性，含 6 个独立参数。

### 4.2 光路倒易的退偏介质

参考 [Arteaga (2013)](https://opg.optica.org/abstract.cfm?URI=ol-38-7-1131); [Arteaga & Kahr (2013)](https://opg.optica.org/abstract.cfm?URI=ol-38-7-1134). 原文是针对沿光传播方向均匀介质的透射问题，但分析结果应该不限于这种情况，只要满足光路倒易 (reciprocal) 性质即可。



**光路倒易**

- 定义为：光路反转后测得的 Mueller 矩阵 $\hat{\mathbf{M}}$，与坐标变换后的原 Mueller 矩阵 $\mathbf{M}$ 相等：$\hat{\mathbf{M}} = \mathbf{O}\mathbf{M}^T\mathbf{O}^{-1}$；
- 光路倒易 Mueller 矩阵具有一定对称性，其微分矩阵满足：$\mathbf{L} = 2diag(\mathbf{L}) - \mathbf{G}\mathbf{L}^T\mathbf{G}$；
- 其中 $\mathbf{O} = diag(1,1,-1,1),\;\mathbf{G}=diag(1,-1,-1,-1)$。



对满足 (或接近) 光路倒易的 Mueller 矩阵，可对其微分矩阵 $\mathbf{L}=\ln{\mathbf{M}}$ 做如下分解

$$
\begin{split}
    \mathbf{L}
    &= \mathbf{L}_m + \mathbf{L}_u & \text{\scriptsize(Ossikovski 2011)} \\
    &= \underbrace{\mathbf{L}_m + \mathbf{L}_u^{nd} \mathbf{L}_m + \mathbf{L}_m \mathbf{L}_u^{nd}}_{\mathbf{L}_m'} + \mathbf{L}_u' & \text{\scriptsize(Arteaga 2013)}
\end{split}
\qquad
%\left\{
\begin{split}
    &\mathbf{L}_m
    = \frac{\mathbf{L} - \mathbf{G}\mathbf{L}^T\mathbf{G}}2
    = \left[\matrix{
        0 & -LD & -LD' & CD \\
        -LD & 0 & CB & LB' \\
        -LD' & -CB & 0 & -LB \\
        CD & -LB' & LB & 0 \\
    }\right]
    \\
    &\mathbf{L}_u
    = \frac{\mathbf{L} + \mathbf{G}\mathbf{L}^T\mathbf{G}}2
    = \left[\matrix{
        A & \Delta p_1 & \Delta p_2 & \Delta p_3 \\
        -\Delta p_1 & A-LDP & \Delta p_4 & \Delta p_5 \\
        -\Delta p_2 & \Delta p_4 & A-LDP' & \Delta p_6 \\
        -\Delta p_3 & \Delta p_5 & \Delta p_6 & A-CDP \\
    }\right]
    \\
    &\mathbf{G}=diag(1,-1,-1,-1)
\end{split}
%\right.
$$

其中

- $\mathbf{L}_u^{nd}$  为 $\mathbf{L}_u$ 的非对角元 $\Delta p_i$ 构成的矩阵，$\Delta p_i$ 与 $\mathbf{L}_m$ 中元素的相对大小反映了偏离光路倒易性质的程度，我觉得可以用 $1-||\mathbf{L}_u^{nd}||_F/||\mathbf{L}_m||_F$ 作为衡量 Mueller 矩阵光路倒易性的指标；
- $\mathbf{L}_m$ 和 $\mathbf{L}_m'$ 分别构成两种 (归一化的) 非退偏估计，$\mathbf{L}_m'$ 相对 $\mathbf{L}_m$ 的改进在于考虑了因时间不可逆机制而卷入退偏分量中的非退偏光学性质；
- 光路倒易 Mueller 矩阵仅含 **10 个独立参数**：$LD,LD',CD,CD',LB,LB',A,LDP,LDP',CDP$，它们的物理意义为 <img src="main.assets/image-20220920102922681.png" alt="image-20220920102922681" style="zoom:20%;" />；
- 3 个退偏参数 $LDP,LDP',CDP$ 决定了样品的退偏性质：
  - $LDP=LDP'=CDP=0$: 非退偏；
  - $0<LDP=LDP'=CDP\le A$: 各向同性退偏；
  - $0<LDP,LDP',CDP\le A$: 各向异性退偏。

## 5. 退偏处理

两种处理方式

- 退偏模拟 (把 RCWA 往实测上靠，非退偏 --> 退偏)：根据退偏的原理，将若干对应于不同参数、结构的非退偏 Mueller 矩阵叠加为退偏 Mueller 矩阵；
- 非退偏估计 (把实测往 RCWA 上靠，退偏 --> 非退偏)：对实验测得的退偏 Mueller 矩阵做非退偏估计，即找一个与之差别最小的非退偏 Mueller 矩阵。

  - 加法分解
    - Cloude 分解：最小化实测 Mueller 矩阵与非退偏估计的 Mueller 之差
    - [Ossikovski (2012)](https://opg.optica.org/abstract.cfm?URI=ol-37-4-578)：最小化实测光强与假想非退偏样品的理论光强之差
    - 回归分解 ([Arwin et al. 2015](https://opg.optica.org/abstract.cfm?URI=oe-23-3-1951))

  - 乘法分解

  - 通过微分矩阵 (Differential matrix) 计算 ([Ossikovski 2011](https://opg.optica.org/ol/abstract.cfm?uri=ol-36-12-2330); [Arteaga 2014](https://linkinghub.elsevier.com/retrieve/pii/S0040609013017124); [Arteaga & Kahr 2013](https://opg.optica.org/abstract.cfm?URI=ol-38-7-1134))


### 5.1 Cloude 加法分解

参考 [Cloude (2009)](https://linkinghub.elsevier.com/retrieve/pii/S0022407309000144)、[Arwin et al. (2015)](https://opg.optica.org/abstract.cfm?URI=oe-23-3-1951) 和 [UTWENTE 参考材料](http://www.mmpolarimetry.com/tutorial-on-mueller-matrix-ellipsometry/)。

任一物理上可实现的退偏 Mueller 矩阵可分解为 4 个非退偏 Mueller 矩阵的线性组合 $\mathbf{M} = \sum_{i=1}^4 \lambda_i\mathbf{M}_i$，步骤如下

1. 求相干矩阵 (Coherency matrix) $\mathbf{C}$

$$
  \begin{gathered}
    Vec(\mathbf{C}) = \mathbf{Q}Vec(\mathbf{M})
    \qquad
    \mathbf{Q} = \left[\matrix{
      \mathbf{Q}_1 &  \mathbf{Q}_2 &  \mathbf{Q}_3 &  \mathbf{Q}_4 \\
      \mathbf{Q}_2 &  \mathbf{Q}_1 & i\mathbf{Q}_4 &-i\mathbf{Q}_3 \\
      \mathbf{Q}_3 &-i\mathbf{Q}_4 &  \mathbf{Q}_1 & i\mathbf{Q}_2 \\
      \mathbf{Q}_4 & i\mathbf{Q}_3 & i\mathbf{Q}_2 &  \mathbf{Q}_1 \\
    }\right]
    \\
    \mathbf{Q}_1=\left[\matrix{1&0&0&0 \\ 0&1&0&0 \\ 0&0&1&0 \\ 0&0&0&1 }\right]\quad
    \mathbf{Q}_2=\left[\matrix{0&1&0&0 \\ 1&0&0&0 \\ 0&0&0&i \\ 0&0&-i&0}\right]\quad
    \mathbf{Q}_3=\left[\matrix{0&0&1&0 \\ 0&0&0&-i \\ 1&0&0&0 \\ 0&i&0&0}\right]\quad
    \mathbf{Q}_4=\left[\matrix{0&0&0&1 \\ 0&0&i&0 \\ 0&-i&0&0 \\ 1&0&0&0}\right]
  \end{gathered}
  % \mathbf{C} = \sum_{i=1}^4\sum_{j=1}^4 m_{ij}(\sigma_i\otimes\sigma_j)
  % \newline
  % \sigma_1 = \left[\matrix{ 1 & 0 \\ 0 & 1 }\right] \quad
  % \sigma_2 = \left[\matrix{ 1 & 0 \\ 0 &-1 }\right] \quad
  % \sigma_3 = \left[\matrix{ 0 & 1 \\ 1 & 0 }\right] \quad
  % \sigma_4 = \left[\matrix{ 0 & i \\-i & 0 }\right] \quad
$$

  其中 $Vec(\mathbf{M})=[m_{11},m_{12},\cdots,m_{44}]^T$ 表示对矩阵做行展开，$\mathbf{Q}$ 是将 Mueller 矩阵变换为相干矩阵的 $16\times16$ 变换矩阵，相干矩阵 $\mathbf{C}$ 为 Hermitian 矩阵

2. 对相干矩阵做特征分解

   $$
   \mathbf{C} = \mathbf{U}\mathbf{\Sigma}\mathbf{U}^H = \sum_{i=1}^4 \lambda_i\mathbf{u}_i\mathbf{u}_i^H
   $$

   其中 $\mathbf{U}=\left[\mathbf{u}_1,\cdots,\mathbf{u}_4\right]$ 为特征列向量组成的酉矩阵，$\mathbf{\Sigma}=diag(\lambda_1,\cdots,\lambda_4)$ 为实特征值组成的对角阵。

   由于 $\mathbf{C}$ 为半正定 Hermitian 矩阵，因此可正交对角化且特征值 $\lambda_i$ 必为非负实数。

3. 回代求各非退偏 Mueller 矩阵分量
   
   $$
   \mathbf{M}_i = \mathbf{Q}^{-1}(\mathbf{u}_i\mathbf{u}_i^H)
   $$

   取最大特征值对应的 $\mathbf{M}_i$ 作为对退偏 Mueller 矩阵 $\mathbf{M}$ 的非退偏估计。



示例代码如下

```python
import numpy as np
from numpy import linalg as LA

def cloude_decomp(M):
    ''' Implement Cloude decomposition on depolarizing Mueller matrix
        references:
            - [Cloude (2009)](https://linkinghub.elsevier.com/retrieve/pii/S0022407309000144)
            - [Arwin et al. (2015)](https://opg.optica.org/abstract.cfm?URI=oe-23-3-1951)
        input:
            - M: 4*4 Mueller matrix
        output:
            - lambs: 4 weights
            - Ms: 4*4*4 nondepolarizing Mueller matrices
    '''
    Q1 = np.array([[1,0,0,0], [0,1,0, 0], [0, 0, 1,0], [0,0, 0, 1]])
    Q2 = np.array([[0,1,0,0], [1,0,0, 0], [0, 0, 0,1j],[0,0,-1j,0]])
    Q3 = np.array([[0,0,1,0], [0,0,0,-1j],[1, 0, 0,0], [0,1j,0, 0]])
    Q4 = np.array([[0,0,0,1], [0,0,1j,0], [0,-1j,0,0], [1,0, 0, 0]])
    # 16*16, transform matrix from Mueller to Coherency matrix
    Q = .5 * np.block([
        [Q1,    Q2,    Q3,    Q4],
        [Q2,    Q1, 1j*Q4,-1j*Q3],
        [Q3,-1j*Q4,    Q1, 1j*Q2],
        [Q4, 1j*Q3,-1j*Q2,    Q1],
    ])
    C = np.reshape(Q @ np.ravel(M), [4,4]) # 4*4, Coherency matrix
    lambs, us = LA.eigh(C) # eigen values and eigen vectors (column)
    Ms = np.reshape([
        LA.solve(Q, np.outer(u, u.conj()).ravel()).real
        for u in us.T ], [4,4,4])

    return lambs, Ms

def depolar_index(M):
    ''' Calculate depolarization index (DI)
        input: 4*4 Mueller matrix
        output: 1 DI value
    '''
    return ((LA.norm(M)**2 / M[0,0]**2 - 1.) / 3)**.5

# test example
if __name__ == '__main__':
    # reference Mueller matrix from [Ossikovski (2012)](https://opg.optica.org/abstract.cfm?URI=ol-37-4-578)
    mat_m = np.array([
        [1.,    .0707, .0348,-.0060],
        [.0480, .4099, .0077, .0650],
        [.0162,-.0184, .2243,-.3580],
        [.0021,-.0465, .3571, .1783],
    ])
    lambs, Ms = cloude_decomp(mat_m)

    print(LA.norm(mat_m - np.sum((lambs*Ms.T).T, axis=0))) # check decomposition
    print(depolar_index(mat_m), [depolar_index(m) for m in Ms]) # check polarization
    for lamb, M in zip(lambs, Ms): # check components
        print()
        print(lamb)
        print(lamb*M)
```

### 5.2 基于微分矩阵的非退偏估计

原始 Mueller 矩阵的微分矩阵 $\mathbf{L}$ 不具备非退偏应有的对称性 ($l_{ii}=0\;(i=0\sim3),\;l_{0i}=l_{i0}\;(i=1\sim3),\;l_{ij}=-l_{ji}\;(others)$) ，因此强制恢复其对称性后再反解 Muller 矩阵

$$
\mathbf{L} = \ln{\mathbf{M}}
\quad
\xrightarrow[\mathbf{G} = diag\left(1,\;-1,\;-1,\;-1\right)]{\text{enforce symmetry by}}
\quad
\mathbf{L}' = \frac12 \left[ \mathbf{L} - \mathbf{G}\mathbf{L}^T\mathbf{G} \right]
\quad
\xrightarrow[\text{estimation $\mathbf{M}'$}]{\text{obtain nondepolarizing}}
\quad
\mathbf{M}' = e^{\mathbf{L}'}
$$











李鹏程博士论文



三种常见纯偏振效应：

1. 线相位延迟（双折射效应，波片）

   不同线偏振分量的折射率不同。改变两正交线偏振分量的相位差，改变偏振椭圆形状（线偏振变圆偏振）

2. 线二向衰减（线偏振片，二向色性）

   吸收一个方向的线偏振，对另一方向线偏振透明

3. 旋光（圆相位延迟，圆双折射）

   左旋和右旋圆偏振成分的折射率不同。旋转线偏振的方位角，对圆偏振附加整体相位，改变偏振椭圆倾角



前向/背向：透射光/反射光







电场和磁场各可以表示为 Jones 矢量与一个简谐函数的乘积的实部

$$
\mathbf{E}(z,t) = \mathbf{e} \cdot e^{i(kz-\omega t)} \qquad
\mathbf{H}(z,t) = \mathbf{h} \cdot e^{i(kz-\omega t)}
$$

其中 $z$ 为传播方向，Jones 矢量 $\mathbf{e}$ 和 $\mathbf{h}$ 为复矢量，且都只有 $x,y$ 分量（因为电磁波为横波）。电和磁通过介质的波阻抗联系起来。

电磁波的偏振状态就是 $\mathbf{e}$ 的两个 (复数) 分量的比值 $e_y/e_x$，该状态可以用两个参数 $Q,\phi$ 来描述，因为 $e_x,e_y$ 都可以表示为

$$
e_x = e^{i\phi_{e_x}} \sqrt{|e_x|^2+|e_y|^2} \sqrt{\frac{1+Q}2},\newline
e_y = e^{i\phi_{e_x}} \sqrt{|e_x|^2+|e_y|^2} \sqrt{\frac{1-Q}2} e^{i\phi}
$$

其中 $-1<Q<1$.

根据相位差 $\phi$ 的不同，有线性偏振，椭圆偏振，圆形偏振
