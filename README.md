# Régression linéaire
On a deux principales méthodes : la méthode des moindres carrés, et celle de la descente par gradient.

## Méthode des moindres carrés

https://github.com/DisqueColvert46/shibuya/blob/main/maths.md#m%C3%A9thode-des-moindres-carr%C3%A9s

## Méthode de descente par gradient

On dispose d'un système linéaire $AX=B$ avec $X$ pour inconnue.
La méthode consiste à trouver le minimum de la fonction qui à $X$ associe $\lVert AX-B \rVert^2$ en commençant par une solution $X_0$ puis en faisant varier cette solution d'un faible pas $\eta$ selon l'opposé du gradient de la fonction en $X_0$, donné par $2(A^tAX_0-A^tB)$, et en répétant le processus. En suivant l'opposé du gradient, on cherche alors à se diriger dans le sens opposé au valeurs plus élevées, donc vers les valeurs plus faibles.

Pour $n\in\mathbb{N}$, on a alors $X_{n+1} = X_n - \eta* 2(A^tAX_0-A^tB)$

En itérant, on espère donc arriver sur un minimum de la fonction.

Bien sûr, le minimum peut ne pas être unique ou tel que le gradient finisse par stagner autour du minimum sans se rapprocher. C'est pourquoi on demande à la boucle dans l'algorithme de s'arrêter lorsque la variance des normes des 10 derniers gradients et quasiment nulle ("quasiment" faisant référence à une valeur $\epsilon$ que l'on peut modifier dans le code).

Ici, on a utilisé un pas constant pour simplifier. Une version plus complexe mais qui donne de meilleurs résultats consiste en un calcul intermédiaire de la meilleure valeur de $\eta$ pour se rapprocher du minimum le mieux possible.

## Exemple utilisé

L'exemple utilisé dans le code a été généré de la façon suivante : on définit 100 points sur $\mathbb{R}^2$ d'abscisses $0, 1, ..., 99$ et pour le point d'abscisse $n\in \{ 0,...,99\}$, l'ordonnée est choisi aléatoirement entre $100$ et $100-n$. Le but était d'avoir un nuage assez chaotique, mais où la droite représentative que les programmes trouveront puisse être devinée "à l'oeil".

L'exemple généré est alors le tableau $[100, 99, 98, 99, 98, 98, 96, 96, 97, 95, 98, 91, 92, 90, 94, 85, 86, 87, 89, 88, 85, 90, 81, 86, 90, 89, 99, 77, 81, 71, 70, 69, 98, 93, 70, 81, 72, 66, 62, 72, 100, 70, 69, 66, 92, 70, 55, 64, 64, 53, 98, 63, 64, 66, 48, 82, 61, 79, 45, 59, 72, 65, 65, 60, 46, 94, 51, 37, 98, 77, 84, 47, 83, 84, 66, 80, 61, 23, 58, 79, 60, 37, 29, 99, 51, 34, 42, 58, 14, 88, 54, 25, 54, 50, 66, 19, 44, 26, 42, 90]$
Voici une représentation graphique :

![](https://github.com/DisqueColvert46/regression/blob/main/exemple.png)

On veut obtenir la droite qui représente le mieux ce nuage de points, c'est-à-dire un vecteur de couple (abscisse x, ordonnée y) avec x parcourant les entiers de $0$ à $99$, et $y = ax + b$ avec $a$ et $b$ réels fixés. Ainsi, on traduit le problème matriciellement par $AX=B$ avec
$A = \begin{pmatrix} 0 & 1 \\ 
. & . \\
. & . \\
99 & 1\end{pmatrix}$; $X = \begin{pmatrix} a \\ b \end{pmatrix}$; et $B = \begin{pmatrix} 100 \\ ... \\ 42 \\ 90 \end{pmatrix}$

## Résultats

Pour la méthode des moindres carrés, avec l'exemple et les valeurs de précision inscrites dans le code, on obtient $X = (-0.518272,97.234474)$.
Voici une représentation graphique :

![](https://github.com/DisqueColvert46/regression/blob/main/moindres_carre.png)



Pour la méthode de descente par gradient, avec l'exemple et les valeurs de précision inscrites dans le code, on obtient $X = (-0.512607, 96.858696)$.
Voici une représentation graphique :

![](https://github.com/DisqueColvert46/regression/blob/main/descente_gradient.png)

Les deux droites ensembles :

![](https://github.com/DisqueColvert46/regression/blob/main/resultats.png)

Les programmes ont été compilé par `gcc .\moindres_carre.c -o mc.exe` et `gcc .\descente_gradient.c -o dg.exe`
