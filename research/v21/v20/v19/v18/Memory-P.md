# Сохранение нижней полосы до любого фиксированного степенного времени

Редакция после внутренней рецензии. Ниже дан более короткий вариант доказательства центрального следствия с ослабленной количественной вероятностной оценкой. Он обходится без леммы о последнем плохом радиусе, без подсчёта перекрывающихся исключений на нескольких масштабах и без нормализации растущего порядка. Точная экспоненциальная зависимость от N из редакции 0.15 остаётся отдельной заявкой. Приложение с локальными леммами приведено прямо здесь на языке исходного математического черновика.

## 1. Формулировка

$N\ge10$, $K=\mathrm{tridiag}(-1,5,-1)$ с закреплёнными концами, $M=\mathrm{diag}(m_x)$ с независимыми равномерными массами на $[1/2,3/2]$. В массовых координатах $y=M^{1/2}X,\ v=\dot y$ имеем $D=M^{-1/2}KM^{-1/2}$, $2I\le D\le14I$ и
$$
 H=H_0+g\sum_x X_x^4/4=N,\qquad
 H_0=(\|v\|^2+\|\sqrt D y\|^2)/2.
$$
Пусть $u_j$ — ортонормированные моды D в порядке возрастания $\lambda_j=\omega_j^2$, $E_j=((u_j^\top v)^2+\omega_j^2(u_j^\top y)^2)/2$. До общего масштабирования задаём $N/k$ в первых $k=\lfloor N/10\rfloor$ модах и ноль в остальных. Число $N/k$ не превышает 19. Фазы произвольны. Оба поля умножаем на один положительный множитель $s\le1$ до выполнения $H=N$.

Для любого фиксированного $p>0$, любого $\epsilon>0$, $U=\{\lfloor N/2\rfloor,\ldots,N\}$ утверждаем
$$
 \lim_{g\downarrow0}\limsup_{N\to\infty}
 \Pr_m\left(\exists\phi,\;0\le t\le g^{-p}:
 \sum_{j\in U}E_j(t)>\epsilon N\ \text{или}\ H_0(t)<(1-\epsilon)N\right)=0. \tag{P}
$$
Для среднего по времени от нуля до t берём определение $\xi$ из [Fu и др., (16)–(19)](https://arxiv.org/pdf/2603.23347). При нулевой энергии U определяем $\xi=0$. По максимуму энтропии $\xi\le4|U|\sum_{j\in U}\overline E_j/(N\overline{H_0})$. При $\epsilon=0.1$ правая часть вне исключения в (P) меньше 1/2 для больших N. Тем самым (P) исключает в том же порядке пределов первое достижение $\xi\ge1/2$ за это окно. Это следствие остаётся верным для любого нормированного неотрицательного усреднения внутри окна. Время определяется в каждой конечной цепи. Существование предельного времени для бесконечной цепи не предполагается.

## 2. Одно событие для всех фаз без пространственных масок на множестве радиусов

Из спектральной оценки приложения §2.1, применяя Коши к двум перестановкам x и z, получаем
$$
 \mathbb E C_{xz}\le Ce^{-c|x-z|},\qquad C_{xz}=\sum_j |u_j(x)u_j(z)| .
$$
Эта часть применима к настоящим закреплённым концам, где крайняя диагональ K равна 5 вместо 4, начальные и конечные матрицы переноса остаются равномерно ограниченными вместе с обратными. На любом узле
$$
 R_x=\sum_j|u_j(x)|\le\sum_z C_{xz},\quad C_{xz}\le1,\qquad
 \Pr(R_x>B)\le C e^{-cB}\quad(B\ge 8).
$$
Первое следует из $\|u_j\|_1\ge1$. Участок $|z-x|\le B/8$ даёт меньше $B/2$, к остатку применяем Маркова. Ни здесь, ни ниже не требуется независимости разных строк.

Сырые поля $y^0,v^0,\sqrt D y^0$ на x ограничены $C R_x$ одновременно для всех фаз по границе энергии моды и щели над нулём. Положим $Z_N=N^{-1}\sum_x R_x^4$. Тогда $\sup_N\mathbb E Z_N<\infty$ и $1-s^2\le CgZ_N$. Любое, даже зависимое от всех масс и фаз, множество доли $\rho$ несёт не больше $CN\sqrt{\rho Z_N}$ квадрата нормы каждого стартового поля. Этот вывод переносится на поля после общей нормировки.

## 3. Оценка поля на типичном блоке

Достаточно взять $p\ge1$. Фиксируем $T=g^{-p}$, $L=\lceil\log^3(1/g)\rceil$, $S=\lceil T^8\rceil$ и фиксированный целый $r>p+1$. На главной сетке выделяем блоки длины L. Для оценки произвольного внутреннего блока берём вокруг него вспомогательный свободный интервал B длины S. Блоки ближе S к стенкам и неполные остатки помечаем отдельно. Лишь у динамики на B свободные концы. Переписываем туда начальные данные без перенормировки.

С вероятностью отказа не более $CS e^{-cL}$ поля на B при старте ограничены L сразу для всех фаз по §2. Замостим B непересекающимися свободными блоками длины L. Успех блока определяется только внутренними массами по приложению §§2–3. Для малых g его вероятность не ниже 1/2. Вероятность пробега L отказов не выше $S2^{-L}$. Вспомогательное замощение может зависеть от положения выбранного главного блока. Оно не определяет, какие глобальные моды мы сохраним.

На каждом успешном вспомогательном блоке используем центральный исправленный разрез приложения (8). До первого достижения полем $L^4$ энергия ячейки между соседними разрезами с поправкой справа минус поправка слева меняется не более чем на $2Tq_L=o(1)$. На свободных концах поправка ноль. Ячейки имеют длину $O(L^2)$ и стартовую энергию с поправками $O(L^4)$, поскольку $gL^4=o(1)$ и каждая начальная амплитуда не больше L. Части разрезанных блоков заменены суммами неотрицательных модовых энергий с ошибками $O(gL^C)$. Для узла внутри разрезанного блока складываем энергии двух соседних ячеек, возвращая полную энергию этого блока. Все оставшиеся внутренние пружины неотрицательны. Пиннинг и кинетическая энергия дают $CL^2<L^4$ для любого поля. Остановка невозможна.

Для настоящей цепи положим $w_i=\exp(-\mathrm{dist}(i,B)/S)$ и включим в $e_i$ половины соседних пружин, у стенки — всю пружину к ней. Уравнение непрерывности даёт $|(\sum w_i e_i)'|\le C\sum w_i e_i/S$ по оценке тока через соседние энергии. Начальная взвешенная сумма даже после супремума по фазам имеет ожидание $O(S)$ по §2. Вне события вероятности $O(S^{-1/2})$ она на всём окне не превосходит $2S^{3/2}$ по Маркову и Гронуоллу. Внутри B и на двух внешних соседях получаем
$$
 |y_i|+|v_i|\le CS^{3/4},\qquad
 g|y_i|^2\le C\sqrt g\, S^{3/4}.
$$
Второй вывод использует **квартичную** часть энергии. Для вспомогательной динамики ту же вторую оценку с изменением C даёт уже полученная граница $CL^2$. На отрезке между решениями производная кубической силы ограничена $C S^{3/4}$, поскольку $0<g\le1$. В норме максимума двух разностей на B с весом $\exp(-\mathrm{dist}(i,\text{главный блок и два соседа}))$ соседние веса сравнимы, невключённые внешние силы действуют только на концах B. Разности первоначально нулевые. Гронуолл даёт сверху
$$
 CT S^{3/4}\exp[-cS+CT(1+S^{3/4})]=o(1),
$$
так как $T/S^{1/4}\to0$. Значит, настоящие поля на выбранном главном блоке и соседях меньше $L^4$ одновременно для всех фаз.

## 4. Суммирование потерь и отделение частот

Пусть $\rho_N$ — суммарная доля узлов главных блоков без контроля поля, без собственной успешной нормальной формы или в исключённых концах. Тогда по линейности ожидания
$$
 \mathbb E\rho_N\le C(S+L)/N + o_g(1)
 +CS e^{-cL}+S2^{-L}+CS^{-1/2}.
$$
В $o_g(1)$ входит вероятность неуспеха одного главного L-блока. Его отказ **не** исключает целиком интервал S. Зависимость событий для разных главных блоков здесь не мешает. Из (P)-порядка пределов следует $\rho_N\to0$ по вероятности, $Z_N$ ограничена по вероятности, значит $\rho_N Z_N\to0$ по вероятности без независимости.

В каждом оставшемся блоке берём только собственные векторы свободного блока с центрами дальше $2L^{3/4}$ от краёв. Обозначим их продолженные нулями столбцы через J, локальные собственные значения через $\Lambda$. Отброшенные краевые **моды**, в отличие от неуспешных блоков, поддержаны с точностью $L^C e^{-c\sqrt L}$ внутри полос суммарной доли $O(L^{-1/4})$. Граница в операторной норме следует из оценки каждой компоненты и блочной структуры. Для обоих полей $a=v(0),\sqrt D y(0)$ поэтому
$$
 N^{-1}\|(1-JJ^\top)a\|^2\le C\sqrt{(\rho_N+CL^{-1/4}) Z_N}+o_g(1).
$$
Имеем $\|DJ-J\Lambda\|\le L^C e^{-c\sqrt L}$, поскольку различие настоящих и свободных концов действует лишь на граничные компоненты и соседей. Из телескопирования степеней и приближения полиномами на $[2,14]$ получаем $\|f(D)J-Jf(\Lambda)\|=o_g(1)$ для любой фиксированной непрерывной f равномерно по N.

С вероятностью $1-Ce^{-cN}$ имеем $\lambda_k\le25/6$ и $\min_U\lambda_j\ge4.8$ для больших N. Для нижней полосы достаточно k нечётных узлов массой хотя бы 1.2 по минимаксу и биномиальной оценке. Число уровней ниже s равно отрицательному индексу $K-sM$, который меняется максимум на единицу при замене одной массы. При $s=5$ его среднее $N/2$ по отражению $m\mapsto2-m$ и знакопеременной смене координат. В $(4.8,5)$ среднее число уровней не меньше $cN$. Действительно, на непересекающихся отрезках большой фиксированной длины с промежутками в два узла имеем с положительной вероятностью все массы близко к 1. Синусоида Дирихле с собственным значением близким к 4.9 и нормированными концами $O(1/\sqrt{\text{длина}})$ даёт невязку меньше 0.09. Невязки разных проб ортогональны. Минимакс для $(D-4.9)^2$ и затем ограниченные разности при 4.8 дают нужный результат.

Оставим $J_-$ со значениями до 4.5. Применяя приближение для f, равной 1 до $25/6$ и нулю от 4.5, удаляем остальные столбцы с потерей $o_g(N)$ в начальной энергии. Для f, равной 1 до 4.5 и нулю от 4.8, получаем $\|P_U J_-\|=o_g(1)$. При $f(x)=\sqrt x$ сумма локальных гармонических энергий $J_-$ в любой момент равна половине суммы квадратов проекций $v,\sqrt D y$ на эти столбцы с ошибкой $o_g(N)$ по положительности H. На старте это $N[1-o_{\Pr}(1)]$ по оценке $1-s^2$ и предыдущим потерям. Оценка (6) приложения меняет сумму на $o_g(N)$ равномерно до T. Так как $H_0\le N$, вне $J_-$ остаётся $o_{\Pr}(N)$, и малость $\|P_U J_-\|$ завершает доказательство (P).

**Границы.** Здесь нет оценки экспоненциального хвоста по N, перестановки пределов и вывода о вечной локализации. Англоязычное приложение воспроизводит нужную локальную часть прежней редакции. В нём $b=3$, $m_-=1/2$, $m_+=3/2$, $[a,A]=[2,14]$, $x_i=X_i$, D на свободном блоке соответствует двум диагональным элементам 4 на концах. Глобальные закреплённые концы используются как описано в §2 выше.

---

# Приложение. Локальные леммы с фиксированным порядком


## 2. Two spectral estimates for a free box of length L

All constants below can depend on fixed parameters and on the chosen finite order. Powers denoted by $C$ are finite and need not be the same. We give details because the disorder enters the kinetic energy. A theorem about iid on-site spring constants cannot be applied to D by treating its entries as independent.

### 2.1 Counting and localization

For fixed $E\in[a,A]$ consider $B_E=K-EM$. Its independent diagonal randomness has bounded densities uniformly in E. A k-dimensional spectral subspace of D in $[E-h,E+h]$, mapped by $M^{-1/2}$, satisfies $\|B_E z\|\le m_+h\|z\|$. By singular-value min-max at least k eigenvalues of $B_E$ are in the expanded interval about zero. The [Wegner and Minami bounds for independent diagonal randomness](https://arxiv.org/abs/0804.3202) therefore give
$$
\mathbb E\, n_D([E-h,E+h])\le CLh,\qquad
\Pr\{\operatorname{gap}_{\min}(D)<h\}\le CL^2h. \tag{2}
$$
For the second bound cover the spectral interval by $O(1/h)$ overlapping intervals and use the second factorial moment. The deterministic endpoints of K pose no difficulty.

Here is a direct transfer argument for the localization input. A physical eigenvector $f=M^{-1/2}u$ obeys
$$
(f_{i+1},f_i)^\top=T_i(E)(f_i,f_{i-1})^\top,\quad
T_i(E)=\begin{pmatrix}2+b-Em_i&-1\\1&0\end{pmatrix}
$$
in the interior, with $2+b$ replaced at free endpoints by $1+b$. There exist $0<s<1,c,C>0$ such that for every unit vector e and interval of n interior sites,
$$
\mathbb E\|T_n(E)\cdots T_1(E)e\|^{-s}\le C e^{-cn}. \tag{3}
$$
For clarity, the standard Furstenberg argument used here is as follows. At fixed E the group contains a nontrivial shear from two different masses. Its only possible finite invariant set of directions is contained in the horizontal line, which a transfer matrix moves. The group is noncompact and strongly irreducible, with a proximal element (multiply a large shear by a transfer matrix). Hence there is a unique stationary projective law with strictly positive mean log growth by Furstenberg's theorem and formula. See the [one-dimensional transfer-matrix background](https://arxiv.org/abs/1706.06135). The expected log growth per step converges uniformly in starting direction at fixed E by the Cesàro occupation measures on the compact projective line. Every subsequential weak limit is stationary, even for varying starting directions. Thus some fixed finite block has strictly positive expected log growth uniformly in e. Continuity extends that block estimate to a neighborhood of E. A finite cover of $[a,A]$, bounded inverses and Taylor expansion in small s give a common s and a strict contraction of the negative moment on each of the selected blocks. Iterate the block chosen for the fixed E using independence, absorbing a bounded remainder. This proves (3).

For $j>i$, start a solution at the right boundary with $f_L=1,f_{L+1}=0$ using the endpoint rule. At fixed E the resulting ratio $f_j/f_i$ is independent of $m_i$. Starting from $(f_j,f_{j+1})$ and propagating leftwards, apply (3) and integrate the final projection at site $i+1$. Uniformly for $x^2+y^2=1$ the mean of $|(c_0-Em)x-y|^{-s}$ is bounded. For small $|x|$ the denominator is bounded away from zero, otherwise use bounded density. Consequently $\mathbb E|f_j/f_i|^s\le C e^{-c|j-i|}$. Adjacent indices and one endpoint transfer cost a constant. The same argument applies from the other end.

For an eigenpair, normalize $f^\top Mf=1$. Then $\partial_{m_i}\lambda=-\lambda f_i^2$. At fixed other masses the determinant of $B_E$ is affine in $m_i$, so for almost every E at most one solution $m_i$ occurs among all branches. Constant branches have zero weight at i. Changing variables in the $m_i$ integral, and using bounded masses and density, gives
$$
\mathbb E\sum_\gamma |u_\gamma(i)|^{2-s}|u_\gamma(j)|^s
\le C\int_a^A\mathbb E_{\ne i}|f_j(E)/f_i(E)|^s\,dE
\le Ce^{-c|i-j|}.
$$
All Jacobi eigenvalues are simple. Zeros at particular sites and poles of the ratios can be omitted from this change of variable. With a center $c_\gamma$ at a maximal component, $|u_\gamma(c_\gamma)|\ge L^{-1/2}$. Markov's inequality and a union bound give with probability $1-o(1)$
$$
|u_\gamma(j)|\le e^{-c_1\sqrt L}\quad
\text{for every }\gamma,\ |j-c_\gamma|\ge\sqrt L .\tag{4}
$$
Only this coarse version is needed.

### 2.2 A finite-window transversality argument for sums of frequencies

**Claim.** For every fixed integer d there is $B(d)<\infty$ such that with probability tending to one
$$
\min_{0<\|\ell\|_1\le d,\ \ell\in\mathbb Z^L}
|\ell\cdot\omega|\ge L^{-B(d)}. \tag{5}
$$
Pair cancellations are removed before taking this minimum.

Fix $k\le d$ distinct spectral parameters $e_\alpha\in[a,A]$. At a starting site represent the weighted squares of k independent transfer solutions by symmetric two by two matrices $X_\alpha$ (signed rank one is allowed). Each step updates them by $X_\alpha\mapsto T(e_\alpha) X_\alpha T(e_\alpha)^\top$ using a common mass. The observation is $Y=\sum_\alpha(X_\alpha)_{11}$, the sum of the signed squares. We allow all symmetric matrices to obtain a stronger rank test.

For any nonzero tuple X the observations at steps $0,\ldots,k$ cannot all be identically zero polynomials of the next k masses. Indeed the coefficient of $\prod_{i=1}^t m_i^2$ in $Y_t$ is $\sum_\alpha e_\alpha^{2t}(X_\alpha)_{11}$. At $t=0,\ldots,k-1$ these vanish only when every first entry vanishes, by Vandermonde. Apply the same argument after one arbitrary step, using the remaining observations. For each $\alpha$, $(c_0-e_\alpha m)^2 X_{11}-2(c_0-e_\alpha m)X_{12}+X_{22}$ must vanish identically, forcing the other entries to vanish too. This argument permits an endpoint value of $c_0$.

Use J consecutive groups of k transfers, observing all $Jk+1$ sites, with $J=4k+1$. At fixed initial parameters $(e,X)$, $\sum_\alpha\|X_\alpha\|_F^2=1$, each new group satisfying all the zero observations costs at least one dimension among its k mass variables. The tuple stays nonzero by invertibility. The semialgebraic fiber dimension theorem applied successively bounds the dimension of all bad parameter and mass tuples by $J(k-1)+4k-1<Jk$. Here the parameters are chosen once for the whole window. Thus the closure $\mathcal B$ of the projection of bad tuples with **distinct** energies to the window masses has codimension at least one. This step avoids any independence assumption between eigenvectors and the chosen masses.

On the compact domain allowing coincident energies as well, the zero set of $\max_t|Y_t|$ is contained in the zero set of $\mathrm{dist}(m,\mathcal B)\prod_{\alpha<\beta}|e_\alpha-e_\beta|$ (use distance 1 if empty). The [semialgebraic Łojasiewicz inequality](https://arxiv.org/abs/2211.10034) bounds the former from below by a positive constant times a finite power of the latter. The volume of the h-neighborhood of a fixed compact semialgebraic set of codimension at least one is $O(h)$, e.g. by the real-algebraic tube bound applied to a containing proper hypersurface. All dimensions here are fixed. Exclude windows within $L^{-4}$ of the bad sets, in either direction and for all $k\le d$. This costs $O_d(L^{-3})$ by bounded density. Exclude eigenvalue gaps below $L^{-5}$ by (2).

Now set $F=\ell\cdot\omega$. Its gradient has entries $-\frac12\sum_\alpha\ell_\alpha\omega_\alpha f_\alpha(i)^2$. Choose a maximal site for one participating mode and a direction with enough sites left. At the start of this window take $X_\alpha$ to be the outer product of the current and previous physical components multiplied by $-\ell_\alpha\omega_\alpha/2$. Its tuple norm is at least $c/L$. At a free boundary use zero for the missing component and the endpoint transfer. Applying the normalized window estimate therefore gives $\|\nabla_m F\|_\infty\ge L^{-C_d}$ on the retained event, simultaneously for all such F and large L.

To turn this into (5), slice along each possible mass coordinate i. In a neighborhood of radius $c L^{-5}$ of any retained point the gap stays at least $L^{-5}/2$ by the operator Lipschitz estimate. Second derivatives along the slice are at most $C_d L^5$ by the simple-eigenvalue second derivative formula and bounded first two matrix derivatives. Divide the mass interval into cells shorter than $c_d L^{-C_d-6}$. In any cell containing a retained point with $|\partial_iF|\ge L^{-C_d}$ the derivative has constant sign and magnitude at least $L^{-C_d}/2$ throughout the cell. The sublevel length there is at most $4\epsilon L^{C_d}$. Sum over polynomially many cells, i and $O_d(L^d)$ choices of $\ell$. Bounded conditional density and $\epsilon=L^{-B(d)}$ with B sufficiently large prove (5). This establishes an existence estimate, with very poor constants.


For the tube estimate one can use the [covering bound for bounded real algebraic sets](https://arxiv.org/abs/2311.05116). A semialgebraic set of empty interior lies in a proper algebraic set, by a finite sign decomposition. Cover its intersection with a fixed, slightly enlarged cube by $O(h^{1-Jk})$ balls of radius h. All sets depend on the fixed order but not on L.

## 3. Local invariants and corrected cuts

Fix $p>0$, an integer $r>p$, $d=2r+2$, $L=\lceil(\log(1/g))^3\rceil$, and $T=g^{-p}$. Call a free box good when (4) and (5) hold. Here the free box uses the local mass-scaled coordinates and the symbols defined in the main text. In estimates below the fields on the box and its two neighbors are bounded by $L^4$ in sup norm. The main text, section 3, justifies this condition where needed. Write
$$
q_L=L^C(g^{r+1}+e^{-c\sqrt L}),\quad Tq_L=o(1),\quad gL^C=o(1).
$$
Use larger fixed C and smaller c when needed.

### 3.1 Finite-order algebra and locality

In a good box take complex canonical coordinates $z_j=(\omega_j Q_j+iP_j)/\sqrt{2\omega_j}$, where $Q,P$ are box modal coordinates. Thus $\{z_j,\bar z_k\}=-i\delta_{jk}$ and $H_0=\sum\omega_j |z_j|^2$. Work modulo $g^{r+1}$ throughout the construction. At order h remove each monomial $z^a\bar z^b$ with $a\ne b$ by the Lie transform generated at order h by the negative of its coefficient divided by the corresponding eigenvalue of the homological operator $\{\cdot,H_0\}$, namely $-i(a-b)\cdot\omega$. Take the transform as $\exp(g^h\{\chi_h,\cdot\})$. Keep the diagonal unchanged. Induction gives a real formal Poisson automorphism U with $Z=UH_{\rm box}$ polynomial in the actions only. At order h the degree is $2h+2$ since each bracket reduces total degree by two. By (5), the number of terms and the magnitudes of all coefficients in these finite operations are bounded by powers of L. This includes the inverse and any fixed number of derivatives on the stated ball. There is no convergence assumption on an infinite series.

For a mode j define $I_j=[U^{-1}\omega_j|z_j|^2]_{\le r}$. Then
$$
|I_j-E^{\rm box}_j|\le g L^C,\qquad
|\{I_j,H_{\rm box}\}|\le g^{r+1}L^C.
$$
The second bound follows by the formal identity up to order r and evaluation of the remaining polynomial. If its center is at least $L^{3/4}$ from either end then every endpoint derivative of $I_j$ is at most $L^C e^{-c\sqrt L}$.

Here and below the locality argument is as follows. A quartic vertex is a sum over sites of products of four mode functions at the same site, times bounded factors. Unless every center is within $\sqrt L$ of that site, the summand is exponentially small by (4). A quadratic harmonic vertex has only one mode label. A Poisson bracket joins two expressions through a common mode, including this mode in their history even when it disappears by contraction. Monomial projections, homological inversion and taking the diagonal do not enlarge this history. Thus each nonzero term is represented by a connected collection of vertices of bounded size depending only on r. Barring an exponentially small factor, its centers have diameter at most $C_r\sqrt L$. Differentiation at an endpoint supplies a further mode function there. Fixed powers from all sums, denominators, and evaluations preserve exponential smallness. This proves the assertion for $I_j$. In an embedded box, exterior bonds add forces only at its endpoints, so
$$
\left|E^{\rm box}_j(t)-E^{\rm box}_j(0)\right|
\le 2gL^C+Tq_L \qquad(0\le t\le T). \tag{6}
$$

### 3.2 A partition of energy with small current

Bisect a good box at a central bond. Let $H_B^-$ be the physical box energy to the left, sharing that bond equally. Let $\pi$ set all modes centered on the right to zero in a polynomial. Define
$$
A=[U^{-1}\pi U H_{\rm box}]_{\le r},\qquad C_B=A-H_B^- .
$$
Since $\pi Z$ and Z commute, $|\{A,H_{\rm box}\}|\le g^{r+1} L^C$. Its leading term is the sum of harmonic energies of modes centered on the left. Also
$$
\left|\nabla_{\mathrm{ends}} C_B\right|\le L^C e^{-c\sqrt L}. \tag{7}
$$
In detail, $A-\pi H_{\rm box}=U^{-1}[\pi,U]H_{\rm box}$ to this order. In the commutator, histories entirely on the left cancel, while histories entirely on the right give zero since the degrees are positive. Each surviving history connects both sides, or contains an exponentially small vertex. Subsequent brackets retain connectedness. Hence (7) holds for this difference. For $\pi H_0-H_{0,B}^-$, at the left endpoint the omitted right modes are tails, and at the right endpoint all retained left modes are tails. For $\pi V-V_B^-$ expand each site term in modes. At a left site only terms with at least one right center remain, at a right site only terms with all left centers remain. To contribute to an endpoint derivative without a small factor the site and all its centers would have to be within $2\sqrt L$ of that endpoint, which contradicts these conditions. This proves (7).

Let $H^-$ be the energy of the *entire* chain on the left of the same cut, sharing the bond equally. Its derivative is the same flux as for $H_B^-$ under the free box Hamiltonian, since the current across the central bond depends only on the two adjacent sites. Explicitly it is $(x_{i+1}-x_i)(\dot x_i+\dot x_{i+1})/2$. Consequently
$$
\left|\frac{d}{dt}(H^-+C_B)\right|
\le |\{A,H_{\rm box}\}|+|\{C_B,H_{\mathrm{exterior\ bonds}}\}|
\le q_L. \tag{8}
$$
For the right share use $-C_B$. A bound on the instantaneous physical current itself is unnecessary.
