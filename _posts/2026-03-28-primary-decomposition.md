---
layout: post
title: "Idéaux Primaires"
date: 2026-08-06
---

<script src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-mml-chtml.js"></script>

Les notes de cours de Peter Stevenhagen [Number Rings](https://kconrad.math.uconn.edu/math5230f08/stevenhagen.pdf) commencent par une présentation de la décomposition des idéaux inversibles d'un sous-anneau $$R$$ d'un corps de nombres $$\mathbb{K}$$ puis la spécialisation de cette décomposition au cas où $$R$$ est de Dedekind.

Nous détaillons ici les non-dits de ces notes de cours au sujet des idéaux primaires et la localisation puis nous illustrons comment l'hypothèse $$R$$ de Dedekind du Théorème 2.18 de ces notes est fondamental.

# Idéaux primaires

Soit $$R$$ un anneau commutatif, un idéal propre $$I$$ de $$R$$ est primaire si $$xy \in I \Rightarrow x \in I$$ ou $$ \exists n > 0, y^n  \in I$$.

__Proposition :__ Si $$I$$ est primaire alors $$\sqrt{I}$$ est premier.

La preuve élémentaire et sans difficulté est laissée au lecteur.
Dans le cas où $$I$$ est primaire $$\sqrt{I} = \mathfrak{p}$$ est premier et on dit que $$I$$ est $$\mathfrak{p}$$-primaire.

__Proposition :__ Si $$\sqrt{I}$$ est maximal alors $$I$$ est primaire.

_Preuve :_ Soit $$I$$ tel que $$\sqrt{I} = \mathfrak{m}$$ soit maximal. 
Soient $$x, y \in R \mid xy \in I$$ et $$y \notin \mathfrak{m}$$, alors $$\mathfrak{m} + yR = R$$.
D'où : $$\exists m \in \mathfrak{m}, r \in R \mid 1 = m + yr$$ et $$\exists n \in \mathbb{N} \mid m^n \in I$$.
En particulier $$1 = 1^n = (m + yr)^n = m^n + ys$$, $$s \in R$$.
Finalement $$x = x.1 = xm^n+s(xy) \in I \quad \square $$.

# Décomposition primaire

En suivant l'exposition faisant le lien entre le Théorème 2.14 et le Théorème 2.16, nous détaillons quelques points.

Soit $$R$$ un sous-anneau d'un corps de nombres, $$I$$ un idéal inversible de $$R$$ et $$\mathfrak{p}$$ un idéal premier non nul de $$R$$.
P. Stevenhagen défini $$I_{(\mathfrak{p})} = I_{\mathfrak{p}} \cap R$$ comme la partie $$\mathfrak{p}$$-primaire de $$I$$.
Vérifions que $$I_{(\mathfrak{p})}$$ est $$\mathfrak{p}$$-primaire.

En suivant la preuve du Théorème 2.14, $$\mathfrak{p}^nR_{\mathfrak{p}} \subset I_{\mathfrak{p}}$$ pour un certain $$n \in \mathbb{N}$$.
En particulier $$\mathfrak{p}^nR_{\mathfrak{p}} \cap R \subset I_{\mathfrak{p}} \cap R = I_{(\mathfrak{p})}$$.
Or $$\mathfrak{p}^nR_{\mathfrak{p}} \cap R = \mathfrak{p}^n$$  (voir [Exercice 6](https://math.stanford.edu/~conrad/210BPage/handouts/math210b-localization)).
Donc $$\mathfrak{p}^n \subset I_{(\mathfrak{p})}$$, donc $$\mathfrak{p} \subset \sqrt{I_{(\mathfrak{p})}}$$. 
Or $$\mathfrak{p}$$ est maximal puisque $$R$$ est de dimension de Krull $$1$$, i.e.  $$\mathfrak{p} = \sqrt{I_{(\mathfrak{p})}}$$.



# Cas de l'ordre maximal

Dans le cas où $$R$$ n'est pas de Dedekind, en suivant l'exposition du cours cité on a 

$$I = \bigcap_{I \subset \mathfrak{p}}  I_{(\mathfrak{p})} = \prod_{I \subset \mathfrak{p}}  I_{(\mathfrak{p})} $$

De plus, pour tout idéal premier $$\mathfrak{p}$$ divisant $$I$$ on a $$\mathfrak{p}^n \subset I_{(\mathfrak{p})} \subset \mathfrak{p}$$ et pour tout premier $$\mathfrak{q}$$ différent de $$\mathfrak{p}$$ on a $$\mathfrak{p} + \mathfrak{q} = R$$ donc pour $$n$$ assez grand $$\mathfrak{p}^n + \mathfrak{q}^n = R$$ (il suffit de remarquer que $$R = (\mathfrak{p} + \mathfrak{q})^{2n}$$ est contenu dans $$\mathfrak{p}^n + \mathfrak{q}^n $$).
Donc $$I_{(\mathfrak{p})} + I_{(\mathfrak{q})} = R$$.

En particulier, dans le cas où $$R$$ est de Dedekind
$$ I_{(\mathfrak{p})} = I_{\mathfrak{p}} \cap R = \mathfrak{p}^nR_{\mathfrak{p}} \cap R = \mathfrak{p}^n$$

où on a utilisé le Théorème 2.17 puis [Exercice 6](https://math.stanford.edu/~conrad/210BPage/handouts/math210b-localization), ainsi $$v_{\mathfrak{p}}(I_{(\mathfrak{p})}) = n$$ est bien défini.


# Cas des ordres non maximaux

On exhibe une situation d'un idéal inversible dans anneau non intégralement clos pour lequel on donne la décomposition du Théorème 2.16  mais pour lequel une décomposition de la forme donnée au Théorème 2.18 n'existe pas.

Soit $$R = \mathbb{Z}[i\sqrt{5}]$$ l'ordre de conducteur $$2$$ dans l'anneau des entiers de $$\mathbb{K} = \mathbb{Q}(i\sqrt{5})$$.

Soit $$\mathfrak{p}_2 = (2,1+i\sqrt{5}) = 2\mathbb{Z} + (1+i\sqrt{5})\mathbb{Z}$$. 
C'est un premier de $$R$$.
En effet
$$R \simeq \mathbb{Z}[X]/(X^2+5)$$
Donc 
$$R/\mathfrak{p}_2 \simeq \mathbb{Z}[X]/(X^2+5, 2, 1 + X) \simeq \mathbb{F}_2$$

	
__L'idéal $$2R$$ est $$\mathfrak{p}_2$$-primaire.__

En effet,  d'après les isomorphismes suivants

$$ R/2R \simeq \mathbb{Z}[X]/(X^2+1, 2) \simeq  \mathbb{F}_2[X]/((X+1)^2)$$

L'anneau $$R/2R$$ contient comme unique premier $$\overline{(X+1)}$$, donc $$\textrm{Nil}(R/2R) = \overline{(X+1)}R/2R$$.

En notant $$\varphi : R \to R/2R \simeq \mathbb{Z}[X]/((X+1)^2, 2) $$, on a $$\sqrt{2R} = \varphi^{-1}(\sqrt{(0)})$$, i.e. $$\sqrt{2R} = \varphi^{-1}(2, 1+X) = \mathfrak{p}_2$$

Donc $$\sqrt{2R}= \mathfrak{p}_2$$ est maximal, i.e. $$2R$$ est $$\mathfrak{p}_2$$-primaire.

__L'idéal $$2R$$ n'est pas une puissance de $$\mathfrak{p}_2$$.__

Tout d'abord $$\mathfrak{p}_2^2 = 2\mathfrak{p}_2$$ car $$\mathfrak{p}_2^2 = (4, 2(1+i\sqrt{5}),(1+i\sqrt{5})^2) = (4, 2(1+i\sqrt{5}), 1+2i\sqrt{5}-5) = 2\mathfrak{p}_2 $$.
On en déduit

$$\forall n \geq 1, \quad  \mathfrak{p}_2^n = 2^{n-1}\mathfrak{p}_2$$.

De plus, $$2R \subset \mathfrak{p}_2$$ mais $$2R \neq \mathfrak{p}_2$$ car $$2R$$ n'est pas premier.

Si il existe $$n \geq 2$$ tel que $$2R \subset \mathfrak{p}_2^n = 2^{n-1}\mathfrak{p}_2$$ alors 

$$\exists a \in \mathfrak{p}_2 \mid  2 = 2^{n-1}a \Rightarrow 1 = 2^{n-2}a \in \mathfrak{p}_2$$

ce qui est absurde. 
Donc $$\forall n \in \mathbb{N}, \quad 2R \neq \mathfrak{p}_2^n$$.

Donc l'idéal inversible (car principal) $$2R$$ est égal à sa composante $$\mathfrak{p}_2$$-primaire mais n'est pas une puissance de $$\mathfrak{p}_2$$.
Avec les notations du début de cette note, cela signifie que la décomposition en composantes $$\mathfrak{p}$$-primaires selon le Théorème 2.16 de $$I = 2R$$ est

$$ I = 2R$$

Avec $$\sqrt{2R} = \mathfrak{p}_2$$ et pourtant il n'y a pas de décomposition de $$2R$$ au sens du Théorème 2.18, i.e.

$$\forall n \in \mathbb{N}, \quad I \neq \mathfrak{p}_2^n$$.

