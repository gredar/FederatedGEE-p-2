---
title: "Generalised estimating equations in a federated network: bias-corrected sandwich estimators from site summaries, disclosure, and comparison with two-stage pooling"
author:
  - Dario Gregori^1,2^
  - "[co-authors to be added]"
date: "Draft of 8 December 2026"
bibliography: references.bib
link-citations: true
---

^1^ Unit of Biostatistics, Epidemiology and Public Health, Department of Cardiac, Thoracic, Vascular Sciences and Public Health, University of Padova, Padova, Italy

^2^ BIOSTAT-X, Institute of Pediatric Research "Città della Speranza", Padova, Italy

Correspondence: Dario Gregori (ORCID 0000-0001-7906-0580)

Running title: Federated generalised estimating equations

Keywords: clustered data; DataSHIELD; distributed analysis; federated analysis; generalised estimating equations; longitudinal data; sandwich variance; small-sample correction

# Abstract

Generalised estimating equations (GEE) are the standard tool for population-averaged effects when outcomes are clustered or repeated. In a federated network, where participant-level data remain at the sites, the GEE of the pooled data can be reproduced from site summaries provided that every cluster lies within one site, as Jones and colleagues showed in 2013. Four practical questions remain: inference with few clusters, the site as the cluster, what the messages disclose about a small site, and when an analysis at each site followed by meta-analysis can replace the one-stage fit. We show that the Mancl–DeRouen, Kauermann–Carroll and Fay–Graubard corrections of the sandwich estimator cost one additional round, because they depend on a cluster only through two $p \times p$ quantities held by its site and on a matrix that the coordinator can broadcast; when each site is one cluster the coordinator computes them from the messages of the last iteration. We describe what each message discloses and note that every reply enters through a sum, which permits secure aggregation. In simulations with five small sites, two-stage pooling with uncorrected site standard errors covered in 86% of replicates at 40 patients, with a variance 34 to 48% larger than that of the one-stage analysis, which kept nominal coverage. With 6 to 24 sites as clusters, uncorrected intervals for a site-level covariate covered in 74 to 91% of replicates and Fay–Graubard intervals with a $t$ reference in 95 to 96%. On an open three-centre trial with repeated binary outcomes the method reproduced the pooled analysis to $10^{-10}$.

# 1 Introduction

Multi-site studies often cannot bring their participant-level data together. Legal constraints, institutional policy and the terms of consent keep the records at the hospitals or cohorts that collected them, and the analysis has to travel instead. In a federated analysis each site computes summaries of its own data at the request of a coordinator, who combines them; nothing at the level of the participant leaves a site. For generalised linear models the combination loses nothing: the score vector and the information matrix are sums over observations, so the sums of the sites' contributions are those of the pooled data, and iterating on them returns the pooled estimate [@wolfson2010; @jones2012; @wu2012]. DataSHIELD has made this route available to epidemiological consortia for more than a decade [@gaye2014].

Many multi-site studies have correlated outcomes. Patients are measured repeatedly, and patients of the same hospital resemble one another. When the question concerns the population-averaged effect of a treatment or an exposure, the standard tool is a marginal model fitted by generalised estimating equations (GEE), with a working correlation matrix and a robust, or sandwich, covariance estimator [@liang1986; @zeger1988]. In a network the clusters are of two kinds: those that live inside a site, such as the visits of a patient, and the sites themselves.

That GEE can be fitted without pooling the data is not new. @jones2013 considered studies that hold the same variables on different participants, with all the measurements of a cluster in one study, and showed that every quantity in the algorithm of Liang and Zeger is then a sum of study-level summaries: the residual moments that estimate the scale and, for the exchangeable, autoregressive, $m$-dependent and unstructured working correlations, the correlation parameters; the score vector and the information matrix; and the middle term of the sandwich. On the data of 537 children divided into three studies, their code reproduced the estimates and robust standard errors of the pooled fit to four decimal places. The method entered the early DataSHIELD client packages as the function `ds.gee` [@sw_dsgee]. In that implementation each server returns, at the current coefficients, a score vector, an information matrix and the sum over its clusters of the outer products of the cluster scores, from which the client forms the update and the sandwich covariance; the correlation and scale parameters are pooled from site sums in a preceding call. The server functions were still listed among the aggregate methods of dsBase 5.0.0 in 2019, but the function was not carried into version 6: the reference manual of dsBase 6.3.5 contains no GEE function [@sw_dsbase], and correlated data are now handled there by mixed models fitted at each site and combined by study-level meta-analysis. Related results exist for special cases and neighbouring models. @shu2019 obtained adjusted risk ratios by modified Poisson regression, with its sandwich variance, from site-level summaries when every individual is its own cluster, and @shu2020 did the same for an inverse-probability-weighted Cox model. Distributed algorithms for linear and generalised linear mixed models reproduce or approximate the pooled likelihood [@luo2022a; @luo2022c; @yan2023]. One-shot methods trade exactness for a single round of communication [@lin2011; @duan2020a], and a recent preprint passes a renewable estimating equation from site to site for survival pseudo-observations [@jang2025].

<!-- The description of ds.gee, here, in Section 3 and in the Discussion, rests on its public source code as shown by rdrr.io (ds.gee, alphaPhiDS, scoreVectDS, geehelper2); see reference-check.md. -->

Four questions that matter in practice remain open, to our knowledge. The first is inference when clusters are few. The sandwich estimator is biased downwards when the number of clusters is small, and corrected versions are now routine in cluster-randomised trials [@mancl2001; @kauermann2001; @fay2001; @li2015; @thompson2021]. A network often has a handful of sites, and when the sites are the clusters the problem is at its most acute. Whether the corrected estimators can be computed from site messages, and at what cost, has not been set out. The second is the case in which the site is the cluster, where no site can compute a sandwich of its own. The third is disclosure. @jones2013 state that the summaries are non-disclosing provided a study holds a sufficient number of clusters, and ask that the statistics required by any new class of model be examined with care; what the messages of a GEE reveal about a site that falls short of that number has not been examined. The fourth is the alternative that current platforms offer, a model fitted at each site followed by meta-analysis of the estimates. Such an analysis often gives results close to those of the individual-level analysis, as Jones et al. also note; when it can replace the one-stage GEE, and when it cannot, is an empirical question [@debray2013; @burke2017].

This paper addresses the four questions. We restate the federated GEE, under the condition of Jones et al. that every cluster lies within one site, in a form that takes one exchange for each iteration and applies the independence, exchangeable and first-order autoregressive working correlations without forming any matrix of the size of a cluster. We show that the Mancl–DeRouen, Kauermann–Carroll and Fay–Graubard corrections depend on a cluster only through two $p \times p$ quantities that the site already holds and on one matrix that the coordinator can broadcast, so that all three cost a single additional round; and that, when a site is one cluster, the coordinator can compute every sandwich estimator from the messages of the last iteration, with no additional round. We describe what the messages disclose and which of them can be hidden by secure aggregation without changing the result. Two simulation studies compare the one-stage analysis with two-stage pooling when sites are small, and examine the corrected estimators when the sites are the clusters. The method is applied to an open multicentre trial with repeated binary outcomes, whose three centres play the role of sites. The code that produces every result is available with the paper.

# 2 Methods

## 2.1 Marginal model and estimating equations

Let cluster $i$ ($i = 1, \dots, m$) contribute observations $(y_{ij}, \mathbf{x}_{ij})$, $j = 1, \dots, n_i$, with $N = \sum_i n_i$. The marginal mean $\mu_{ij} = \operatorname{E}(Y_{ij} \mid \mathbf{x}_{ij})$ follows $g(\mu_{ij}) = \mathbf{x}_{ij}^\top \boldsymbol\beta$ for a link function $g$ and a $p$-vector $\boldsymbol\beta$, and the variance is $\phi\, v(\mu_{ij})$ for a known function $v$. Write $\mathbf{y}_i$ and $\boldsymbol\mu_i$ for the vectors of outcomes and means of cluster $i$, $\mathbf{D}_i = \partial \boldsymbol\mu_i / \partial \boldsymbol\beta^\top$, $\mathbf{A}_i = \operatorname{diag}\{v(\mu_{ij})\}$, and $\mathbf{V}_i = \mathbf{A}_i^{1/2} \mathbf{R}_i(\alpha) \mathbf{A}_i^{1/2}$ for the working covariance, in which $\mathbf{R}_i(\alpha)$ is a working correlation matrix and the scale $\phi$ is left out because it cancels from everything that follows except the model-based covariance. The GEE estimator solves [@liang1986]

$$
\mathbf{U}(\boldsymbol\beta, \alpha) = \sum_{i=1}^{m} \mathbf{U}_i(\boldsymbol\beta, \alpha) = \mathbf{0}, \qquad \mathbf{U}_i = \mathbf{D}_i^\top \mathbf{V}_i^{-1} (\mathbf{y}_i - \boldsymbol\mu_i), \tag{1}
$$

by Fisher scoring, $\boldsymbol\beta \leftarrow \boldsymbol\beta + \mathbf{B}^{-1} \mathbf{U}$, with

$$
\mathbf{B}(\boldsymbol\beta, \alpha) = \sum_{i=1}^{m} \mathbf{B}_i, \qquad \mathbf{B}_i = \mathbf{D}_i^\top \mathbf{V}_i^{-1} \mathbf{D}_i . \tag{2}
$$

The nuisance parameters are estimated by moments of the Pearson residuals $e_{ij} = (y_{ij} - \mu_{ij}) / v(\mu_{ij})^{1/2}$. Let $\mathcal{P}_i$ be the set of pairs of observations of cluster $i$ that the working structure uses: all pairs $j < l$ for the exchangeable structure, the pairs of adjacent observations for the first-order autoregressive structure, AR(1), and none for independence. With $P = \sum_i |\mathcal{P}_i|$,

$$
\hat\phi = \frac{1}{N - \delta p} \sum_{i=1}^{m} \sum_{j=1}^{n_i} e_{ij}^2 , \qquad
\hat\alpha = \frac{1}{\hat\phi\,(P - \delta p)} \sum_{i=1}^{m} \sum_{(j,l) \in \mathcal{P}_i} e_{ij} e_{il} , \tag{3}
$$

where $\delta = 1$ gives the estimators of @liang1986 and $\delta = 0$ those obtained from estimating equations for the nuisance parameters, as in the R package geepack [@halekoh2006]. The solution $(\hat{\boldsymbol\beta}, \hat\alpha, \hat\phi)$ satisfies (1) and (3) together.

The covariance of $\hat{\boldsymbol\beta}$ is estimated by the sandwich

$$
\hat{\mathbf{V}}_{\mathrm{LZ}} = \mathbf{B}^{-1} \mathbf{M}\, \mathbf{B}^{-1}, \qquad \mathbf{M} = \sum_{i=1}^{m} \mathbf{U}_i \mathbf{U}_i^\top , \tag{4}
$$

evaluated at the solution, which is consistent as $m \to \infty$ whatever the true correlation within clusters, provided the mean model is correct and the clusters are independent [@liang1986]. The model-based covariance $\hat\phi\, \mathbf{B}^{-1}$ requires the working covariance to be right.

## 2.2 The federated setting

The data are held by $K$ sites. Site $k$ holds the clusters $i \in \mathcal{C}_k$, $m_k = |\mathcal{C}_k|$ of them, with $N_k$ observations and $P_k$ pairs. A coordinator, who holds no data, sends requests to the sites and receives their replies. We assume throughout that the sites follow the protocol and hold harmonised variables.

One condition carries the method. It is the assumption of @jones2013.

**Nesting.** Every cluster lies within one site: the sets $\mathcal{C}_1, \dots, \mathcal{C}_K$ partition $\{1, \dots, m\}$.

The condition holds by construction when the clusters are patients with repeated measurements and no patient is followed at two sites, and when the clusters are the sites. It can be verified without any identifier leaving a site: each site sends a keyed hash of each of its cluster identifiers, computed with a key that the sites share and the coordinator does not hold, and the coordinator checks that no hash arrives from two sites.

## 2.3 Additivity and the algorithm

For site $k$ and given $(\boldsymbol\beta, \alpha)$ define the site sums

$$
\mathbf{U}_{[k]} = \sum_{i \in \mathcal{C}_k} \mathbf{U}_i, \quad
\mathbf{B}_{[k]} = \sum_{i \in \mathcal{C}_k} \mathbf{B}_i, \quad
s_{[k]} = \sum_{i \in \mathcal{C}_k} \sum_{j} e_{ij}^2, \quad
c_{[k]} = \sum_{i \in \mathcal{C}_k} \sum_{(j,l) \in \mathcal{P}_i} e_{ij} e_{il} . \tag{5}
$$

**Proposition 1.** Under nesting, each quantity in (5) is a function of the data of site $k$ and of $(\boldsymbol\beta, \alpha)$ only, and for every $(\boldsymbol\beta, \alpha)$

$$
\mathbf{U} = \sum_{k=1}^{K} \mathbf{U}_{[k]}, \qquad \mathbf{B} = \sum_{k=1}^{K} \mathbf{B}_{[k]}, \qquad
\hat\phi = \frac{\sum_k s_{[k]}}{N - \delta p}, \qquad \hat\alpha = \frac{\sum_k c_{[k]}}{\hat\phi\,(P - \delta p)} .
$$

Fisher scoring on the summed replies therefore generates the same sequence of iterates as the same algorithm applied to the pooled data, and its limit is the pooled GEE estimate.

The proof is immediate: each of $\mathbf{U}$, $\mathbf{B}$ and the two moment sums is a sum over clusters, and under nesting a sum over clusters is a sum over sites of sums over each site's own clusters. What deserves attention is where nesting is used. The term $\mathbf{U}_i$ involves $\mathbf{V}_i^{-1}$, which couples all the observations of cluster $i$, and the products $e_{ij} e_{il}$ pair observations of the same cluster; a cluster divided between two sites could be handled by neither. Under the independence working correlation $\mathbf{U}$ and $\mathbf{B}$ are sums over observations and remain additive without nesting, but the sandwich (4) does not, because $\mathbf{U}_i \mathbf{U}_i^\top$ contains the cross-products of the parts of a divided cluster.

Proposition 1 is the result of @jones2013, written for the estimators (3); it extends the argument that underlies the federated generalised linear model [@jones2012; @wu2012]. It is exact for any number of sites and any division of the clusters among them, not an approximation that improves with the size of the sites.

For the three working structures considered here the site needs no matrix of dimension $n_i$. Let $\tilde{\mathbf{D}}_i = \mathbf{A}_i^{-1/2} \mathbf{D}_i$ and $\mathbf{e}_i = \mathbf{A}_i^{-1/2}(\mathbf{y}_i - \boldsymbol\mu_i)$, so that $\mathbf{U}_i = \tilde{\mathbf{D}}_i^\top \mathbf{R}_i^{-1} \mathbf{e}_i$ and $\mathbf{B}_i = \tilde{\mathbf{D}}_i^\top \mathbf{R}_i^{-1} \tilde{\mathbf{D}}_i$. For the exchangeable structure $\mathbf{R}_i^{-1} = (\mathbf{I} - c_i \mathbf{1}\mathbf{1}^\top)/(1 - \alpha)$ with $c_i = \alpha / (1 - \alpha + n_i \alpha)$, and for AR(1) $\mathbf{R}_i^{-1}$ is tridiagonal, so $\mathbf{R}_i^{-1}$ acts on the rows of a cluster through their sum or through their neighbours. This matters when a cluster is a hospital with thousands of patients.

**Algorithm 1 (federated GEE).**

1. *Agreement.* The sites and the coordinator fix the mean model, the coding of categorical covariates, the variance function, the working structure, $\delta$ and the tolerance. Nesting is checked.
2. *Counts.* Each site sends $N_k$, $m_k$ and $P_k$, once.
3. *Start.* The coordinator obtains $\boldsymbol\beta^{(0)}$ as the estimate of the federated generalised linear model, which is the GEE under independence: iterations of step 4 with $\alpha$ held at zero.
4. *Iteration $t$.* The coordinator broadcasts $(\boldsymbol\beta^{(t)}, \alpha^{(t)})$. Site $k$ returns $\mathbf{U}_{[k]}$, $\mathbf{B}_{[k]}$, $s_{[k]}$ and $c_{[k]}$ at those values. The coordinator sums the replies and sets $\boldsymbol\beta^{(t+1)} = \boldsymbol\beta^{(t)} + \mathbf{B}^{-1}\mathbf{U}$, and $\phi^{(t+1)}$ and $\alpha^{(t+1)}$ by (3). The iteration stops when no coefficient and not $\alpha$ changes by more than the tolerance.
5. *Final round.* The coordinator broadcasts $\hat{\boldsymbol\beta}$, $\hat\alpha$ and $\mathbf{B}^{-1}$. Site $k$ returns its meat $\mathbf{M}_{[k]} = \sum_{i \in \mathcal{C}_k} \mathbf{U}_i \mathbf{U}_i^\top$ and the corrected meats of Section 2.4.
6. *Covariance.* The coordinator computes $\mathbf{B}^{-1} \big(\sum_k \mathbf{M}_{[k]}\big) \mathbf{B}^{-1}$ and its corrected versions.

In step 4 the correlation of round $t + 1$ comes from the residuals at $\boldsymbol\beta^{(t)}$, so that one exchange serves both updates, where the algorithm as described by @jones2013 takes two: one for the residual moments and one for the score and the information evaluated at the new $\alpha$. The solution is the same. If the moment estimate of $\alpha$ leaves the range in which $\mathbf{R}_i(\alpha)$ is positive definite for every cluster, the algorithm stops and reports it; estimating equations with an estimated working correlation need not have a solution [@crowder1995], and this is a property of the pooled analysis that the federated analysis inherits.

## 2.4 Sandwich estimators from site messages

The meat in (4) is a sum over clusters and, under nesting, a sum of site meats, which is how @jones2013 and the DataSHIELD implementation obtained robust standard errors [@sw_dsgee]. The estimator is biased downwards when clusters are few, because the residuals of a cluster are shrunk towards zero by the fit to which the cluster contributed. Three corrections are in common use. With the leverage matrix of cluster $i$, $\mathbf{H}_i = \mathbf{D}_i \mathbf{B}^{-1} \mathbf{D}_i^\top \mathbf{V}_i^{-1}$, they replace $\mathbf{U}_i$ in (4) by

$$
\begin{aligned}
\text{MD:}\quad & \tilde{\mathbf{U}}_i = \mathbf{D}_i^\top \mathbf{V}_i^{-1} (\mathbf{I} - \mathbf{H}_i)^{-1} (\mathbf{y}_i - \boldsymbol\mu_i), \\
\text{KC:}\quad & \tilde{\mathbf{U}}_i = \mathbf{D}_i^\top \mathbf{V}_i^{-1} (\mathbf{I} - \mathbf{H}_i)^{-1/2} (\mathbf{y}_i - \boldsymbol\mu_i), \\
\text{FG:}\quad & \tilde{\mathbf{U}}_i = \operatorname{diag}\big\{ (1 - \min(b, [\mathbf{Q}_i]_{rr}))^{-1/2} \big\}\, \mathbf{U}_i, \qquad \mathbf{Q}_i = \mathbf{B}_i \mathbf{B}^{-1},
\end{aligned} \tag{6}
$$

the estimators of @mancl2001, @kauermann2001 and @fay2001, the last with a bound $b < 1$ (0.75 in their paper). The first two are written with an $n_i \times n_i$ matrix that contains $\mathbf{B}^{-1}$, a quantity of the whole network.

**Proposition 2.** Let $\mathbf{G}_i = \mathbf{D}_i^\top \mathbf{V}_i^{-1}$, so that $\mathbf{U}_i = \mathbf{G}_i(\mathbf{y}_i - \boldsymbol\mu_i)$, $\mathbf{B}_i = \mathbf{G}_i \mathbf{D}_i$ and $\mathbf{H}_i = \mathbf{D}_i \mathbf{B}^{-1} \mathbf{G}_i$. Then $\mathbf{G}_i\, f(\mathbf{H}_i) = f(\mathbf{B}_i \mathbf{B}^{-1})\, \mathbf{G}_i$ for every function $f$ given by a power series that converges on the eigenvalues of $\mathbf{B}_i\mathbf{B}^{-1}$. If cluster $i$ does not have leverage one, in particular

$$
\tilde{\mathbf{U}}_i^{\mathrm{MD}} = (\mathbf{I}_p - \mathbf{B}_i \mathbf{B}^{-1})^{-1}\, \mathbf{U}_i, \qquad
\tilde{\mathbf{U}}_i^{\mathrm{KC}} = (\mathbf{I}_p - \mathbf{B}_i \mathbf{B}^{-1})^{-1/2}\, \mathbf{U}_i . \tag{7}
$$

*Proof.* $\mathbf{G}_i \mathbf{H}_i = \mathbf{G}_i \mathbf{D}_i \mathbf{B}^{-1} \mathbf{G}_i = \mathbf{B}_i \mathbf{B}^{-1} \mathbf{G}_i$, hence $\mathbf{G}_i \mathbf{H}_i^r = (\mathbf{B}_i \mathbf{B}^{-1})^r \mathbf{G}_i$ for every $r \geq 0$ and the identity follows term by term. The non-zero eigenvalues of $\mathbf{H}_i$ are those of $\mathbf{B}_i \mathbf{B}^{-1}$, which is similar to the symmetric matrix $\mathbf{B}^{-1/2} \mathbf{B}_i \mathbf{B}^{-1/2}$; they lie in $[0, 1]$ because $\mathbf{B} - \mathbf{B}_i$ is a sum of positive semi-definite matrices, and in $[0, 1)$ unless the cluster has leverage one. On $[0, 1)$ the functions $(1 - x)^{-1}$ and $(1 - x)^{-1/2}$ have convergent power series. $\square$

The matrix $\mathbf{I}_p - \mathbf{B}_i\mathbf{B}^{-1}$ is not symmetric, and its inverse square root in (7) is $\mathbf{B}^{1/2} (\mathbf{I}_p - \mathbf{B}^{-1/2} \mathbf{B}_i \mathbf{B}^{-1/2})^{-1/2} \mathbf{B}^{-1/2}$, obtained from the eigen-decomposition of a symmetric $p \times p$ matrix. For the Mancl–DeRouen estimator, (7) is the Woodbury form $\tilde{\mathbf{U}}_i = \mathbf{B}(\mathbf{B} - \mathbf{B}_i)^{-1} \mathbf{U}_i$: the score of the cluster rescaled as if the bread had been computed without it. Identities of this kind are elementary and are used in software to avoid large inverses. Their consequence for a federation is the following.

**Corollary 1.** Each of the three corrected cluster scores in (6) is a function of the cluster's own $\mathbf{B}_i$ and $\mathbf{U}_i$ and of $\mathbf{B}^{-1}$. A site that receives $\mathbf{B}^{-1}$ can compute the corrected scores of its clusters, and the corrected covariance estimators of the pooled analysis are $\mathbf{B}^{-1}\big(\sum_k \tilde{\mathbf{M}}_{[k]}\big)\mathbf{B}^{-1}$ with $\tilde{\mathbf{M}}_{[k]} = \sum_{i \in \mathcal{C}_k} \tilde{\mathbf{U}}_i \tilde{\mathbf{U}}_i^\top$. They cost one broadcast of $p(p+1)/2$ numbers and one reply.

The leverage of a cluster is taken with respect to the bread of the whole network. A site cannot produce these estimators alone, and the corrections that a site would compute from its own bread, as in a two-stage analysis, are different quantities.

For Wald intervals and tests with few clusters we use a $t$ reference distribution with $m - p$ degrees of freedom in place of the normal, a simple choice that performs acceptably with the corrected estimators [@li2015; @thompson2021]; other approximations to the degrees of freedom exist [@fay2001; @pan2002].

## 2.5 When a site is a cluster

If the observations of a site are correlated and no finer clustering is modelled, the site is the cluster: $\mathcal{C}_k = \{k\}$, $m = K$, and $\mathbf{U}_{[k]}$ and $\mathbf{B}_{[k]}$ are the score and the bread of a single cluster. Three consequences follow.

**Corollary 2.** When every site is one cluster, the coordinator can compute $\hat{\mathbf{V}}_{\mathrm{LZ}}$ and the three corrected estimators from the replies of the last iteration, $\{\mathbf{U}_{[k]}, \mathbf{B}_{[k]}\}$ at $(\hat{\boldsymbol\beta}, \hat\alpha)$: the final round of Algorithm 1 is not needed, and nothing beyond the messages of the point estimate is released.

Under the independence working correlation the point estimate is that of the ordinary federated generalised linear model, so that a network able to fit that model is already able to report standard errors robust to clustering by site.

Second, no site can estimate a sandwich from its own data, and the coefficient of a covariate that is constant within sites is not estimable within any site. The two-stage route does not exist for such a covariate.

Third, the number of clusters is the number of sites. Since $\sum_k \mathbf{U}_{[k]} = \mathbf{0}$ at the solution, the meat has rank at most $\min(p, K - 1)$: with no more sites than coefficients the uncorrected covariance is singular and $m - p$ leaves no degrees of freedom. The small-sample corrections are then not a refinement but a requirement, and with very few sites they may not suffice (Section 4.3).

## 2.6 What travels

Table 1 counts the numbers exchanged. An iteration costs each site $p(p+1)/2 + p + 2$ numbers, two more than an iteration of the federated generalised linear model; the final round costs $p(p+1)/2$ numbers for each covariance estimator requested. The number of iterations depends on the tolerance and on the working structure, not on the number or size of the sites.

**Table 1.** Numbers exchanged in Algorithm 1 for a model with $p$ coefficients; $q = p(p+1)/2$. The correlation moment and $\alpha$ are absent under independence.

| Step | Each site sends | Coordinator broadcasts |
|:--|:--|:--|
| Counts (once) | $N_k$, $m_k$, $P_k$: 3 | none |
| Start (once) | weighted cross-products of the first least-squares step: $q + p$ | none |
| Each iteration | $\mathbf{B}_{[k]}$, $\mathbf{U}_{[k]}$, $s_{[k]}$, $c_{[k]}$: $q + p + 2$ | $\boldsymbol\beta^{(t)}$, $\alpha^{(t)}$: $p + 1$ |
| Final round (once) | $\mathbf{M}_{[k]}$ and each corrected meat: $q$ each | $\hat{\boldsymbol\beta}$, $\hat\alpha$, $\mathbf{B}^{-1}$: $p + 1 + q$ |

## 2.7 The two-stage alternative

In a two-stage analysis each site fits the GEE to its own clusters and sends the estimate $\hat\beta_k$ of the coefficient of interest with its standard error; the coordinator pools the estimates with inverse-variance weights. One round suffices, and the route is available wherever a site can run standard software. It differs from the one-stage analysis in four respects. The model must be estimable at every site, which excludes site-level covariates and, in practice, small sites. Each site estimates its own nuisance parameters, which is more flexible and noisier. The weights are reciprocals of site sandwich variances, themselves biased downwards when a site has few clusters, so that the least reliable estimates can receive the largest weights. And when the sites are the clusters the route is not available at all. With large sites and a common effect the two routes are known to agree closely in the meta-analysis of individual participant data [@debray2013; @burke2017]; the simulations of Section 4 examine the other end.

# 3 What the messages disclose

No row of data leaves a site, but the replies are functions of a site's data, and a small site can be described closely by a few of them. Disclosure control in federated platforms rests on thresholds applied at the server, such as minimum cell counts and a maximum ratio of parameters to records [@avraam2025], and attacks that combine individually permitted outputs are documented [@huth2023]. For the GEE, @jones2013 state that each summary is non-disclosing provided the study holds a sufficient number of clusters, or of participants in the case of the sum of outer products, that models with many parameters relative to the observations should be prohibited, and that repeated calls need restrictions which they leave to later work; they do not say what number is sufficient. The implementation of `ds.gee` that we examined applies no such check in its server function [@sw_dsgee]. We consider the replies of Algorithm 1 in turn, for a coordinator who follows the protocol and inspects what it receives. Section 5 verifies the first three points on a centre of five patients.

*Counts.* $N_k$, $m_k$ and $P_k$ give the sum of the cluster sizes and, for the exchangeable structure, the sum of their squares. For a site with few clusters these moments can determine the sizes themselves, that is, how many patients missed how many visits.

*Start and iteration replies.* These are the replies of the federated generalised linear model, with one or two residual sums added. With categorical covariates they contain tables. For a binary outcome the starting values of the usual algorithm give every observation the same weight, so that the first reply is proportional to $\mathbf{X}_k^\top \mathbf{X}_k$ and to $\mathbf{X}_k^\top (2\mathbf{y}_k - \mathbf{1})$: the numbers of observations, and of events, in the categories that the design matrix distinguishes. Later replies are evaluated at other coefficients and add further equations about the same rows. The two residual sums $s_{[k]}$ and $c_{[k]}$ are functions of the same residuals and add little.

*Final reply.* The meat $\mathbf{M}_{[k]}$ is a sum of $m_k$ matrices of rank one. A site with a single cluster of patients would send $\mathbf{U}_i\mathbf{U}_i^\top$, that is, the score of one patient up to its sign; a site with fewer clusters than coefficients sends a matrix whose rank is the number of its clusters and whose column space is spanned by their scores. When the site is the cluster the meat is a function of a reply already sent (Corollary 2).

*Broadcasts.* The sites receive $\boldsymbol\beta^{(t)}$, $\alpha^{(t)}$ and, in the final round, $\mathbf{B}^{-1}$, which is an aggregate over the whole network. With two sites each can subtract its own bread and learn that of the other.

*Probing.* A site replies at whatever values it receives, and a coordinator who departs from the protocol can choose them to isolate quantities. Under the exchangeable structure, for example, $\alpha$ enters the score only through $c_i$, which depends on the size of the cluster, so that replies at the same coefficients and several values of $\alpha$ separate the contributions of clusters of different sizes; a size that only one cluster of a site has then exposes a quantity of that cluster.

Three safeguards follow. A site should not send its meat in clear unless it holds more clusters than the model has coefficients, and more than the minimum count that its platform applies to tables; the same thresholds on the number of records and of parameters that govern a generalised linear model should govern the iterations. Second, the coordinator uses every reply only through its sum over sites: this holds for the counts, the start, the iterations and the final round, by Propositions 1 and 2. The replies can therefore be submitted to secure aggregation, in which each site adds to its reply random masks agreed pairwise with the other sites, and the masks cancel in the sum [@bonawitz2017]. The coordinator then learns the pooled sums, which are the quantities an analyst of the pooled data would compute, and the estimate is unchanged; with two sites, or with sites that collude, the protection is void. Third, each site can log the values it was asked about, so that a sequence that is not a Fisher-scoring path can be noticed.

# 4 Numerical checks and simulation studies

## 4.1 Implementation and numerical checks

Algorithm 1 was written in R [@rcore2026] as two sets of functions: those of a site, which receive the data of that site and the values broadcast and return the replies of Table 1, and those of the coordinator, which see the replies and nothing else. The mean and variance functions are taken from an R family object. The federation is emulated within one R session; no network is involved. Four checks were made (code file 1).

First, on 180 simulated data sets (Gaussian, binary and count outcomes; the three working structures; 20 data sets for each combination, with 60 to 400 clusters of one to six observations divided unevenly among two to eight sites) the federated fit was compared with the fit to the pooled data by geepack [@halekoh2006], for $\delta = 0$ and the independence and exchangeable structures, and by geeM [@mcdaniel2013], for $\delta = 1$ and all three structures. The largest absolute differences were $1.1 \times 10^{-12}$ for the coefficients, $1.6 \times 10^{-13}$ for the sandwich standard errors and $1.2 \times 10^{-12}$ for $\hat\alpha$.

Second, on the same data sets the corrected standard errors computed from the $p \times p$ forms (7) were compared with a direct evaluation of (6) that forms every $n_i \times n_i$ matrix; they agreed to $10^{-15}$. On one data set the Mancl–DeRouen and Fay–Graubard standard errors were also compared with those of the R package geesmv, with relative differences below $2 \times 10^{-7}$, the precision of the solver that the package calls.

Third, the same data were analysed as one site, as three and as thirty; coefficients, $\hat\alpha$ and standard errors were identical to $2 \times 10^{-16}$, as Proposition 1 requires.

Fourth, with nine sites each forming one cluster, the four covariance estimators computed by the coordinator from the replies of the last iteration (Corollary 2) equalled those of a final round to $3 \times 10^{-16}$.

## 4.2 Study A: small sites, patients as clusters

The two simulation studies are reported under the headings of @morris2019.

*Aims.* To compare the one-stage federated GEE with two-stage pooling when the sites hold few clusters, and to check the coverage of intervals based on the uncorrected and corrected sandwich estimators.

*Data-generating mechanism.* Five sites hold $m$ = 40, 80, 160 or 320 patients between them, in equal shares or in shares of 40, 30, 15, 10 and 5%, so that the smallest site has between 2 and 64 patients. Within each site half the patients are treated. Each patient has a binary outcome at four visits, $t = 0, \dots, 3$, with marginal mean $\operatorname{logit} \mu_{ij} = -0.5 + 0.7\, \mathrm{trt}_i + 0.2\, t_{ij}$. The dependence within a patient comes from thresholding a latent Gaussian vector with exchangeable correlation 0.5 [@emrich1991], which leaves the marginal model exact and gives a correlation of about 0.33 between two outcomes of the same patient. Each visit after the first is missing completely at random with probability 0.1. There is no site effect and the treatment effect is common to the sites, so that both routes estimate the same quantity.

*Estimand.* The marginal log odds ratio of treatment, 0.7.

*Methods.* The one-stage analysis is Algorithm 1 with the exchangeable structure and $\delta = 0$; intervals use $\hat{\mathbf{V}}_{\mathrm{LZ}}$ with the normal reference, and the three corrected estimators with the $t$ reference on $m - 3$ degrees of freedom. The two-stage analysis fits the same GEE at each site and pools the site estimates with inverse-variance weights, taking the site standard errors from the uncorrected sandwich or from the Mancl–DeRouen estimator computed within the site, with the normal reference. A site is left out of the pooling when its fit fails: no convergence, a correlation estimate outside the admissible range, or an estimate beyond 10 in absolute value, the mark of separation.

*Performance measures.* Bias as a percentage of the true value, empirical standard deviation (SD) of the estimates, ratio of the mean standard error to the SD, and coverage of the nominal 95% interval. With 2000 replicates for each of the eight scenarios the Monte Carlo standard error of a coverage of 95% is 0.5 percentage points, and that of the relative bias falls from 1.6% at 40 patients to 0.5% at 320. All methods are applied to the same data sets.

*Results.* All 16 000 one-stage fits converged, in 12 to 13 rounds on average, and agreed with the fit of geepack to the pooled data within $1.2 \times 10^{-8}$ for the coefficients and $2.7 \times 10^{-9}$ for the standard errors, the order of the tolerance. Table 2 and Figure 1 give the comparison.

The one-stage estimator had a relative bias of at most 3.2%. Its uncorrected intervals covered in 93.6 to 95.7% of replicates and the Mancl–DeRouen intervals in 94.2 to 96.4%; the other two corrections lay between.

Two-stage pooling with uncorrected site standard errors covered in 85.8 and 86.3% of replicates at 40 patients and in 92.8 and 90.1% at 80; at 40 patients its mean standard error was about three quarters of the SD of the estimates. With the Mancl–DeRouen estimator at the sites coverage returned to between 94.6 and 95.9%, but precision did not: the variance of the two-stage estimator exceeded that of the one-stage estimator by 34% (equal sites) and 33% (unequal sites) at 40 patients, by 16 and 21% at 80, by 6% at 160 and by 1 to 3% at 320. With unequal sites the two-stage analysis could pool, on average, 3.6 of the five sites at 40 patients and 4.7 at 80; the one-stage analysis used all of them in every replicate.

The two-stage estimate was also further from zero than the one-stage estimate computed on the same data. With equal sites the mean difference was 0.020 (Monte Carlo standard error 0.006) at 40 patients, 0.021 (0.002) at 80, 0.008 (0.001) at 160 and 0.005 (0.0004) at 320, that is, 3% of the true value at the two smaller sizes. Each site estimate carries a small-sample bias, and averaging estimates that share the direction of their bias does not remove it. With unequal sites, where the smallest sites were often left out, the difference was less regular (Table 2).

At 320 patients, 64 per site or at least 16, the two routes were practically equivalent.

**Table 2.** Study A: treatment log odds ratio (true value 0.7), five sites, 2000 replicates per row. One-stage: federated GEE; two-stage: GEE at each site and inverse-variance pooling, with uncorrected (LZ) or Mancl–DeRouen (MD) standard errors at the sites. Bias in % of the true value; SD, empirical standard deviation; coverage of nominal 95% intervals in %.

| Sites | Patients | Smallest site | One-stage: bias | SD | coverage, LZ | coverage, MD | Two-stage: sites pooled | LZ at sites: bias | SD | coverage | MD at sites: bias | SD | coverage |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| equal | 40 | 8 | 2.3 | 0.499 | 93.6 | 95.7 | 4.85 | 5.2 | 0.579 | 85.8 | 5.3 | 0.578 | 95.0 |
| equal | 80 | 16 | 2.5 | 0.327 | 95.2 | 96.0 | 5.00 | 5.5 | 0.352 | 92.8 | 5.6 | 0.352 | 95.4 |
| equal | 160 | 32 | 1.6 | 0.231 | 95.1 | 95.6 | 5.00 | 2.7 | 0.238 | 94.0 | 2.7 | 0.238 | 95.4 |
| equal | 320 | 64 | −0.2 | 0.168 | 94.0 | 94.2 | 5.00 | 0.4 | 0.169 | 93.8 | 0.4 | 0.169 | 94.6 |
| unequal | 40 | 2 | 3.2 | 0.479 | 94.3 | 96.4 | 3.62 | 2.3 | 0.582 | 86.3 | 4.4 | 0.553 | 95.7 |
| unequal | 80 | 4 | 1.8 | 0.328 | 95.2 | 95.8 | 4.67 | 2.2 | 0.375 | 90.1 | 2.8 | 0.361 | 94.8 |
| unequal | 160 | 8 | 1.0 | 0.232 | 95.2 | 95.6 | 4.97 | 2.2 | 0.239 | 93.6 | 2.2 | 0.238 | 95.1 |
| unequal | 320 | 16 | 0.3 | 0.163 | 95.7 | 95.9 | 5.00 | 1.0 | 0.165 | 95.2 | 1.0 | 0.165 | 95.9 |

![**Figure 1.** Study A. (a) Bias of the estimated treatment log odds ratio, in % of the true value; the one-stage estimate does not depend on the covariance estimator and is drawn once. (b) Coverage of the nominal 95% interval; the grey band is the Monte Carlo interval around 0.95 for 2000 replicates. LZ, uncorrected sandwich; MD, Mancl–DeRouen.](../results/fig_study_a.png){width=100%}

## 4.3 Study B: sites as clusters

*Aims.* To examine the sandwich estimators that the coordinator computes from the replies of the last iteration (Corollary 2) when the sites are the clusters and are few, for a covariate that is constant within sites and for one that varies within them.

*Data-generating mechanism.* There are $K$ = 6, 12 or 24 sites, of 50, 75, 100, 150, 200 and 300 participants, the six sizes being repeated as needed (875, 1750 and 3500 participants in all). Half the sites, chosen at random, have a site characteristic $w_k = 1$, and within each site treatment is allocated in equal proportions. The outcome is binary with $\operatorname{logit} \mu = -1 + 0.4\, \mathrm{trt} + 0.4\, w$. The participants of a site share a latent Gaussian component with correlation 0.05, which gives a correlation of about 0.03 between the outcomes of two participants of the same site.

*Estimands.* The marginal log odds ratios of treatment and of the site characteristic, both 0.4.

*Methods.* The GEE with the site as the cluster and the independence working correlation, which is the federated logistic regression, with five intervals: the uncorrected sandwich with the normal reference and, with the $t$ reference on $K - 3$ degrees of freedom, the uncorrected sandwich and the three corrected estimators, all computed by the coordinator from $\{\mathbf{U}_{[k]}, \mathbf{B}_{[k]}\}$. The exchangeable working correlation is a secondary analysis. For the treatment coefficient a two-stage analysis is also made: a logistic regression at each site, with model-based standard errors, and inverse-variance pooling.

*Performance measures.* As in Study A, with 2000 replicates for each $K$.

*Results.* Table 3 and Figure 2 give the results under independence. For the site characteristic the mean uncorrected standard error was 64% of the SD of the estimates with six sites, 81% with 12 and 92% with 24, and the intervals with the normal reference covered in 73.9, 85.7 and 91.2% of replicates. The $t$ reference raised these figures to between 91 and 93%; it widens the interval but does not repair the standard error. Among the corrected estimators, that of Fay and Graubard was nearly unbiased for the SD (ratios of 1.00 to 1.02) and its intervals covered in 96.4, 95.0 and 95.1%. The Kauermann–Carroll standard error remained somewhat small (0.85 to 0.98; coverage 93.7 to 95.2%) and the Mancl–DeRouen one was too large (1.16 to 1.05; coverage 97.3 to 95.7%).

For the treatment coefficient, which varies within sites, the order of the estimators was the same and the differences smaller. With six sites, and so three degrees of freedom, every $t$ interval was conservative (96.3 to 98.4%).

The two-stage analysis of the treatment effect performed as well as the one-stage analysis: coverage of 96.0, 95.0 and 94.8%, and an SD of 0.141, 0.102 and 0.073 against 0.140, 0.101 and 0.071. Its mean exceeded the marginal value by 0.014, 0.008 and 0.011, against 0.009, 0.001 and 0.002 for the one-stage estimate. An analysis within sites estimates the effect conditional on the site, which under this mechanism is about 0.41 and not 0.40. For the site characteristic there is no two-stage analysis to compare.

Under the exchangeable working correlation the fit failed in 89 of the 2000 replicates with six sites, in one with 12 and in none with 24. In 86 of the 89 the moment estimate of $\alpha$ fell below the bound $-1/(n_{\max} - 1)$ at which the working correlation matrix of the largest site ceases to be positive definite; the other three did not converge. Where the fit succeeded, the SD of the coefficient of the site characteristic was 0.347, 0.243 and 0.168, against 0.371, 0.265 and 0.183 under independence, a variance lower by 13 to 16%. The corrected estimators kept their order (coverage with the Fay–Graubard correction 97.6, 95.6 and 95.7%).

**Table 3.** Study B: sites as clusters, independence working correlation, 2000 replicates per row; true value 0.4 for both coefficients. SD, empirical standard deviation of the estimate; SE/SD, mean standard error divided by SD; coverage of nominal 95% intervals in %, with the normal reference or the $t$ reference on $K - 3$ degrees of freedom. LZ, uncorrected sandwich; FG, Fay–Graubard; KC, Kauermann–Carroll; MD, Mancl–DeRouen.

| Coefficient | Sites | SD | SE/SD: LZ | FG | KC | MD | Coverage: LZ, normal | LZ, $t$ | FG, $t$ | KC, $t$ | MD, $t$ |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|--:|
| Site characteristic | 6 | 0.371 | 0.64 | 1.00 | 0.85 | 1.16 | 73.9 | 91.0 | 96.4 | 95.2 | 97.3 |
| Site characteristic | 12 | 0.265 | 0.81 | 1.00 | 0.92 | 1.07 | 85.7 | 90.7 | 95.0 | 93.7 | 96.0 |
| Site characteristic | 24 | 0.183 | 0.92 | 1.02 | 0.98 | 1.05 | 91.2 | 93.0 | 95.1 | 94.4 | 95.7 |
| Treatment (within sites) | 6 | 0.140 | 0.86 | 1.03 | 0.97 | 1.10 | 86.1 | 96.3 | 98.0 | 97.2 | 98.4 |
| Treatment (within sites) | 12 | 0.101 | 0.91 | 0.98 | 0.96 | 1.02 | 89.4 | 94.2 | 95.4 | 95.0 | 96.2 |
| Treatment (within sites) | 24 | 0.071 | 0.95 | 0.98 | 0.97 | 1.00 | 93.0 | 94.4 | 94.8 | 94.8 | 95.4 |

![**Figure 2.** Study B. Coverage of the nominal 95% interval when each site is one cluster, by covariance estimator and reference distribution, for a covariate constant within sites (left) and for treatment allocated within sites (right). Independence working correlation; the grey band is the Monte Carlo interval around 0.95 for 2000 replicates. Abbreviations as in Table 3.](../results/fig_study_b.png){width=100%}

# 5 Application: the TERECO trial

## 5.1 Data and model

The TERECO trial randomised survivors of COVID-19 discharged from three hospitals in China to a six-week home telerehabilitation programme or to brief educational instructions, with randomisation stratified by hospital [@li2022]. Its participant-level data are public [@reinhardt2021]; we used the copy distributed with the RCT Bench collection, at a fixed commit [@rctbench2026]. One of the secondary outcomes was dyspnoea on the modified Medical Research Council scale, assessed at 2, 4, 6 and about 28 weeks and analysed as favourable (no dyspnoea) or not. A binary outcome repeated on the same patient is the kind of data for which a GEE is used, and the trial report analysed it by a log-linear model with standard errors clustered on the participant.

The file holds 119 participants. Four have no dyspnoea assessment; the other 115 contribute 445 assessments, and 103 of them have all four. The three hospitals, which play the role of sites, hold 5, 49 and 61 of the 115 patients, with 17, 190 and 238 assessments. The proportions with a favourable outcome by arm and visit computed from the file equal those of the trial report: 45.0, 61.7, 61.7 and 60.0% in the control arm and 57.4, 66.7, 90.4 and 72.0% in the intervention arm.

The marginal model has a common treatment effect over the visits and one parameter for each visit on the logit scale ($p = 5$), with the patient as the cluster. Every patient belongs to one hospital, so that nesting holds. The model was fitted by Algorithm 1 under the three working structures, with $\delta = 0$ and a tolerance of $10^{-10}$. The pooled file, which exists because the data are public, serves as the reference that a real network does not have.

## 5.2 Estimates

The federated fit on the three centres and the fits of geepack and geeM to the pooled file agreed within $5 \times 10^{-11}$ in every coefficient and standard error. Table 4 gives the estimates.

Under the exchangeable structure the estimated correlation was 0.25 and the odds ratio of being free of dyspnoea, intervention against control, was 1.90 (95% interval 1.13 to 3.20). The independence and AR(1) structures gave 1.94 and 1.87, with similar intervals. Under independence the model-based standard error of the log odds ratio was 0.205, 23% below the sandwich value of 0.266; under the exchangeable structure the two nearly coincided (0.266 and 0.267). With 115 clusters the corrections matter little: the Mancl–DeRouen standard error was 2% larger than the uncorrected one, and with the $t$ reference on 110 degrees of freedom the interval became 1.11 to 3.25.

Randomisation was stratified by hospital, and an analysis would ordinarily account for the centre [@kahan2014]. In a federation the centre indicators are covariates like any other, whose levels the sites agree on before the first round. With them ($p = 7$) the odds ratio was 1.87 (1.11 to 3.17), and the Mancl–DeRouen standard error was 4% larger than the uncorrected one.

The trial report gives a risk ratio at each visit, from a Poisson model with log link adjusted for centre. The corresponding federated analysis is a GEE with the Poisson variance function applied to the binary outcome [@zou2004], the independence working correlation, one treatment coefficient for each visit and the centre indicators ($p = 10$). It gave risk ratios of 1.27 (0.88 to 1.82), 1.08 (0.82 to 1.42), 1.46 (1.17 to 1.82) and 1.20 (0.91 to 1.57) at the four visits; the report gives 1.27 (0.88 to 1.82), 1.08 (0.82 to 1.42), 1.46 (1.17 to 1.82) and 1.22 (0.92 to 1.61). The model of the report also carried an offset, which we did not reproduce and which may account for the difference at the last visit.

**Table 4.** TERECO trial: odds ratio of being free of dyspnoea over weeks 2 to 28, telerehabilitation against control; 115 patients in three centres, 445 assessments. LZ, uncorrected sandwich; MD, Mancl–DeRouen; KC, Kauermann–Carroll; FG, Fay–Graubard; the $t$ reference has 110 degrees of freedom.

| Working correlation | Estimated correlation | Covariance estimator | Reference | Log odds ratio | SE | Odds ratio | 95% interval |
|:--|:--|:--|:--|:--|:--|:--|:--|
| Independence | | LZ | normal | 0.661 | 0.266 | 1.94 | 1.15 to 3.26 |
| Exchangeable | 0.248 | LZ | normal | 0.642 | 0.267 | 1.90 | 1.13 to 3.20 |
| AR(1) | 0.313 | LZ | normal | 0.626 | 0.264 | 1.87 | 1.11 to 3.14 |
| Exchangeable | 0.248 | MD | $t$ | 0.642 | 0.271 | 1.90 | 1.11 to 3.25 |
| Exchangeable | 0.248 | KC | $t$ | 0.642 | 0.269 | 1.90 | 1.11 to 3.24 |
| Exchangeable | 0.248 | FG | $t$ | 0.642 | 0.270 | 1.90 | 1.11 to 3.24 |

## 5.3 What travelled

Table 5 counts the exchanges. The exchangeable fit took 15 rounds: the counts, the start, four iterations with the correlation held at zero, eight with the correlation estimated, and the final round. Each centre sent 347 numbers and received 89. For the largest centre that is fewer than six numbers for each patient; for the smallest it is 69 for each patient, 347 numbers about 17 binary outcomes. The thresholds on records and parameters that Section 3 asks for concern the iterations as much as the final round.

**Table 5.** TERECO trial: exchanges by stage at a tolerance of $10^{-10}$, as rounds / numbers sent by each centre / numbers broadcast by the coordinator.

| Stage | Independence | Exchangeable | AR(1) |
|:--|:--|:--|:--|
| Counts | 1 / 3 / 0 | 1 / 3 / 0 | 1 / 3 / 0 |
| Start | 1 / 20 / 0 | 1 / 20 / 0 | 1 / 20 / 0 |
| Iterations, correlation held at zero | 4 / 84 / 20 | 4 / 88 / 20 | 4 / 88 / 20 |
| Iterations, correlation estimated | none | 8 / 176 / 48 | 9 / 198 / 54 |
| Final round | 1 / 60 / 20 | 1 / 60 / 21 | 1 / 60 / 21 |
| Total | 7 / 167 / 40 | 15 / 347 / 89 | 16 / 369 / 95 |

## 5.4 The two-stage route and the small centre

The centre with five patients cannot be analysed alone: its estimating equations have no finite solution. A two-stage analysis is therefore confined to the other two centres, 110 patients, whose log odds ratios of 0.708 (standard error 0.398) and 0.493 (0.372) pool to 0.594 (0.272; 0.282 with Mancl–DeRouen standard errors at the centres). The one-stage fit to the same two centres gave 0.579 (0.270), and to the three centres 0.642 (0.267). Where both routes are feasible they agree; what separates them here is that the one-stage analysis keeps the five patients.

The small centre is also where the messages say most (Section 3). Its three counts, 17 assessments, five patients and 21 pairs, are compatible with one set of numbers of visits per patient only, so that the coordinator learns how many of the five missed a visit. Its start reply returns the numbers of assessments, and of favourable assessments, in each arm and at each visit; the control arm of this centre has two patients. The meat it sends has rank four, below the number of coefficients, and the implementation flags the centre as holding no more clusters than the model has coefficients. We do not report the values recovered, although the data are public.

When every reply was hidden by pairwise additive masks before it reached the coordinator, no coefficient or standard error changed by more than $10^{-9}$. The residual difference comes from the floating-point masks of this illustration; a deployed protocol works in modular integer arithmetic and is exact [@bonawitz2017].

# 6 Discussion

The GEE of a network whose clusters do not straddle sites can be fitted from site summaries, with the result of the pooled analysis. That was established by @jones2013, who verified it on one data set. This paper adds what is needed to rely on it when clusters or sites are few: the corrected sandwich estimators, at the price of one round, or of none when each site is one cluster; an account of what each message reveals; and evidence on when a site-level analysis followed by pooling can take its place.

The earlier implementation returned the uncorrected sandwich, built the working correlation matrix of every cluster explicitly, and, as far as its public source shows, applied no disclosure check on the server [@sw_dsgee]. It is no longer part of the DataSHIELD base packages [@sw_dsbase]. Our results indicate what a current implementation would need: a final-round function for the corrected meats, working correlations applied without matrices of the size of a cluster, so that a hospital can be a cluster, and server-side rules on the number of clusters relative to the number of coefficients.

Two-stage pooling is attractive because it takes one round and asks of each site only standard software. In Study A it was a sound substitute once every site, or every site that carried weight, held a few dozen clusters. Below that its variance was larger by between a sixth and a half, it left small sites out and, with the uncorrected sandwich at the sites, produced intervals that covered in 86 to 93% of replicates. Correcting the site standard errors repaired the coverage and nothing else. In the trial the two routes agreed on the two large centres and differed by the five patients that only one of them could use. For a covariate that is constant within sites, and whenever the site is the cluster, there is no two-stage analysis.

When the sites are the clusters the choice of covariance estimator decides the inference. For a site-level covariate the uncorrected sandwich with the normal reference, which is what a robust standard error means in most software, covered in 74% of replicates with six sites and had not reached 92% with 24; inflated error rates of this estimator with centres as clusters have been reported for multicentre trials [@kahan2014]. The correction of Fay and Graubard with a $t$ reference kept the nominal level in our settings, in which the sites differed sixfold in size; that of Kauermann and Carroll was slightly liberal and that of Mancl and DeRouen conservative. The ordering agrees with comparisons made for cluster-randomised trials: @lu2007 found that the Mancl–DeRouen estimator generally overestimates the variance, @li2015 recommended the Fay–Graubard correction when cluster sizes vary widely, and @thompson2021, for stepped-wedge trials, found it unbiased with more than 12 clusters and conservative with fewer. With six sites the reference distribution has three degrees of freedom and the intervals are wide whichever estimator is used, which is an accurate statement of how little six sites say about a difference between sites. Resampling methods for few clusters, reviewed for linear models by @mackinnon2023, are a natural next step: a bootstrap that perturbs the site scores would need only the replies that the coordinator already holds. We have not evaluated one.

Also with sites as clusters, the independence working correlation has practical advantages: the point estimate is that of the federated generalised linear model, no further message is needed, and a solution exists whenever that model can be fitted. The exchangeable structure reduced the variance of the site-level coefficient by 13 to 16% in Study B, because it weights the sites more evenly, but with six sites it failed in 4.5% of replicates. We would begin with independence and treat the exchangeable fit as a sensitivity analysis.

@jones2013 expected that parties willing to share the summaries of a generalised linear model would be willing to share the score and the information of a GEE. Our analysis agrees: the iterations of a GEE add little to what the generalised linear model already sends. The exceptions lie elsewhere and concern small sites: the counts, which can reveal the pattern of cluster sizes, and the meat, whose rank is the number of clusters when these are fewer than the coefficients. Both can be withheld from the coordinator by secure aggregation, because every reply enters the computation through a sum. The centre of five patients in the trial shows that these are not remote possibilities, and that the iterations themselves, 347 numbers in that case, deserve the same thresholds as the final reply.

The work has limitations. Nesting excludes patients followed at more than one site, and verifying it requires identifiers that can be compared across sites. The federation was emulated: latency, failures of a site during the iterations and differences in software between sites were not studied, and harmonised variables were assumed. A GEE is valid when data are missing completely at random; weighting for dropout would require weights from a model that must itself be federated or fitted within sites. Three working structures are implemented. The simulations cover binary outcomes, one level of correlation in each study and a treatment effect common to the sites; when the effect varies between sites the two routes estimate different quantities and the comparison changes. The $t$ reference with $m - p$ degrees of freedom is a simple choice among several [@fay2001; @pan2002]. The analysis of disclosure is qualitative, assumes a coordinator who follows the protocol, and gives no formal guarantee of privacy.

Several extensions use the same additivity. An unstructured working correlation needs one moment sum for each pair of occasions. Inverse-probability weights enter the site sums as any other weight. Marginal models for clustered or recurrent survival times are a different case, because the risk sets of a partial likelihood may span sites, and need a separate treatment. The most useful step is probably the plainest: a server-side implementation for an existing platform, with the checks of Section 3.

In summary, a network that can fit a generalised linear model can fit a GEE and report standard errors corrected for a small number of clusters, at the cost of one additional round and with attention to what its smallest sites send.

# Data and code availability

The TERECO data are public [@reinhardt2021]; the file analysed here is `trial14.csv` of the RCT Bench collection at commit ed9ae10 [@rctbench2026], identified by its MD5 checksum in the code. Three R Markdown files accompany the paper: `01_federated_gee.Rmd` (the functions and the numerical checks of Section 4.1), `02_simulation.Rmd` (Studies A and B) and `03_application_tereco.Rmd` (Section 5). Every number, table and figure of Sections 4 and 5 is produced by them; the simulation results are stored with the code, and each replicate has its own seed.

# Declarations

*Author contributions.* [To be completed.]

*Funding.* [To be completed.]

*Conflicts of interest.* [To be completed.]

*Ethics.* The paper uses simulated data and public, anonymised data of a published trial; no new data were collected.

*Use of generative artificial intelligence.* [To be completed by the authors in the form the journal requires. The first draft of the text and of the code was produced with an AI assistant (Claude, Anthropic); the authors are responsible for checking and for the final content.]

# References

::: {#refs}
:::
