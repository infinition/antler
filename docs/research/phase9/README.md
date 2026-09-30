# Phase 9A — lien neutre à un médiateur : contrôle négatif de symétrie

## Décision

Le modèle proposé produit un hopping conditionnel neutre dérivé de son
Hamiltonien microscopique. La diagonalisation exacte, le downfolding et le
Schrieffer–Wolff (SW) concordent. **Il ne réalise cependant pas le lien de
jauge requis : il constitue un contrôle négatif documenté. Phase 9 reste
ouverte.** Aucune optimisation de `t_odd`, extension à deux liens, recherche
de code, dynamique ou Phase 9B n'a été lancée. Une architecture à deux chemins
virtuels reste une décision ultérieure, sans implémentation dans cet audit.

Les fichiers historiques Phase 0–8, le Hamiltonien ANTLER et le papier abélien
ne sont pas modifiés. Seules les exceptions Git et deux commandes CI ont été
ajoutées pour conserver et vérifier ce nouveau dossier.

## Ressources et conventions

On déclare deux modes de matière hard-core `bL,bR`, un **médiateur de charge
un** hard-core `m`, et un qubit neutre `tau`. Le qubit et le couplage
densité `lambda*n_m*tau_z` sont de nouvelles ressources, pas des conséquences
du modèle ANTLER gelé. Aucune réalisation de matériau n'est établie.

```text
H = (Delta + lambda*tau_z)*n_m - Omega*tau_x
    - vL*(bL^dag*m + m^dag*bL) - vR*(bR^dag*m + m^dag*bR)
N = nL + nR + nm
```

Tous les couplages sont réels. Le secteur sans médiateur est réellement bas
en énergie dans la fenêtre enregistrée
`Delta - sqrt(lambda^2+Omega^2) - |Omega| > 0`.
La condition `|v| << |Delta +/- lambda|` seule ne suffirait pas à le garantir.

La base est `index=2*(nL+2*nR+4*nm)+tau`, avec `tau_z=(-1)^tau`.
L'espace complet a dimension 16 ; le secteur nu `P0: nm=0`, dimension 8.
Les dimensions complètes à `N=0,1,2,3` sont `2,6,6,2` et celles de `P0`
sont `2,4,2,0`. Vérifier `[H,N]=0` sur les 16 états évite la tautologie
d'un calcul seulement dans un secteur à charge fixée.

Ce bloc utilise la représentation en bosons hard-core du dépôt. Il ne teste
pas encore une corde corrélée ANTLER ni son insertion dans une échelle.
Aucun terme effectif habillé, contre-terme, pénalité de Gauss, mesure,
post-sélection ou drive n'est inséré dans `H`.

## Dérivation complète au second ordre

Posons `T=bL^dag*bR+bR^dag*bL` et
`F=vL^2*nL+vR^2*nR+vL*vR*T`.
À `Omega=0`, le résultat SW dans `P0` est

```text
H_SW = - Delta/(Delta^2-lambda^2) * F
       + lambda/(Delta^2-lambda^2) * tau_z * F.
```

En écrivant le hopping `-t_even*T-t_odd*tau_z*T`, les signes dérivés sont

```text
t_even =  vL*vR*Delta /(Delta^2-lambda^2)
t_odd  = -vL*vR*lambda/(Delta^2-lambda^2).
```

Les shifts `nL`, `nR`, `nL*tau_z`, `nR*tau_z` sont donc obligatoires et du
**même ordre `v^2`**. Les omettre donnerait une conclusion de symétrie fausse.

Pour `Omega != 0`, on résout indépendamment l'équation SW hermitienne
`A*S-S*C=B`, où `A=P0 H P0`, `B=P0 H Q0`, `C=Q0 H Q0`, puis
`H_SW=A+(S*B^dag+B*S^dag)/2`. Le solveur diagonalise séparément `A` et `C`.
Le raccourci `A-B*C^-1*B^dag` n'est pas valable ici : `A` n'est plus nul et
le champ neutre ne commute pas avec le détuning conditionnel.

La résolution analytique donne aussi, indépendamment du solveur :

```text
D  = Delta^2-lambda^2
Q  = D^2-4*Delta^2*Omega^2
k0 = -Delta*(D-4*Omega^2)/Q
kx = 2*lambda^2*Omega/Q
kz = lambda*D/Q
H_SW = -Omega*tau_x + F*(k0*I+kx*tau_x+kz*tau_z).
```

À champ fini, `nL*tau_x`, `nR*tau_x` et `T*tau_x` apparaissent donc aussi
à l'ordre deux. Le dernier viole Gauss ; les shifts en `tau_x` commutent avec
les générateurs testés. Tous sont enregistrés.

Pour `Delta=1, lambda=0.4, Omega=0, vL=0.01, vR=0.008` :

| Terme dans H_SW | Coefficient | Gauss aux deux extrémités |
|---|---:|---|
| `T` | `-9.523809524e-5` | viole |
| `tau_z*T` | `+3.809523810e-5` | commute |
| `nL` | `-1.190476190e-4` | commute |
| `nR` | `-7.619047619e-5` | commute |
| `tau_z*nL` | `+4.761904762e-5` | viole |
| `tau_z*nR` | `+3.047619048e-5` | viole |

Ce tableau donne les monômes en densités ; le JSON donne séparément les
**64 coefficients de Pauli**, y compris les zéros, dans l'ordre
`n_R,n_L,tau`, pour le Hamiltonien exact réduit et pour SW. Les normalisations
diffèrent : `T=(X_R X_L+Y_R Y_L)/2`. Chaque mot possède ses commutateurs aux
deux extrémités et son ajustement en puissance de `v`. La contribution nue
`-Omega*tau_x` est soustraite avant d'ajuster les termes induits ; les termes
sous le plancher numérique sont marqués indéterminés, sans exposant inventé.

## Downfolding exact et projection de symétrie

Les huit vecteurs propres bas forment `Psi`. La décomposition polaire de
`P0*Psi=M` fournit `U`, et `W=Psi*U^dag` est l'isométrie vers l'espace bas
exact avec `P0*W` positif. On définit `H_eff=W^dag*H*W`. Son spectre doit
reproduire celui des huit états bas ; ce contrôle vérifie la reconstruction,
**pas indépendamment la convergence SW**.
Chaque paire propre est en plus testée dans le Schur dépendant de l'énergie
`A+B*(E-C)^-1*B^dag`. L'erreur entre le résultat exact et SW est ensuite
mesurée séparément. Cette distinction suit le cadre SW de
[Bravyi, DiVincenzo et Loss](https://arxiv.org/abs/1105.0675).

Les générateurs candidats sont construits explicitement :

```text
G_L = (1-2*nL)*tau_x
G_R = (1-2*nR)*tau_x.
```

Ils sont hermitiens, commutants et involutifs. Leur extension microscopique
agit identiquement sur le médiateur. C'est la convention testée ; cet audit
ne prétend pas exclure toute autre assignation ou toute symétrie habillée.

Deux tests distincts sont conservés, avec la norme opérateur :

1. `||[H_eff,G_i|P0]||` dans le repère nu canonique ;
2. `||W^dag*[H,G_i]*W|| = ||[H_eff,W^dag*G_i*W]||` dans le secteur bas exact.

Le JSON vérifie l'identité matricielle du second test, donne ses valeurs
dans chacun des secteurs `N=0,1,2`, et rapporte la fuite du générateur hors
du sous-espace bas et son défaut d'involution après projection. On ne
renormalise pas artificiellement `W^dag*G_i*W` en un nouvel opérateur de Pauli.
Le projecteur bas est `P_low=W W^dag` : la norme du second test égale celle
de `P_low*[H,G_i]*P_low` dans l'espace complet.

Projeter seulement sur le secteur **nu** `nm=0` donnerait `P0 H P0=-Omega*tau_x`
et un commutateur nul, car les processus virtuels auraient été effacés.
Un test unitaire détecte explicitement ce faux raccourci.

Enfin, la moyenne sur `{I,G_L,G_R,G_L*G_R}` extrait la composante invariante
de `H_eff`. La norme de tout le résidu mesure les parasites violant la
symétrie sans sélectionner seulement quelques coefficients favorables.

## Résultats enregistrés

La série déterministe prend `vL=0.08,0.04,0.02,0.01`, `vR=0.8*vL`,
`Delta=1`, `lambda=0.4`, à `Omega=0` puis `0.07`. Ce sont des tests de
convergence, pas une optimisation. Six contrôles supplémentaires
testent `lambda=0`, `lambda=-0.4` et `vR=0` aux deux champs.

| Diagnostic | Omega=0 | Omega=0.07 |
|---|---:|---:|
| Exposant ajusté de `|t_odd|` | 1.97946 | 1.97849 |
| Exposant de `||H_eff-H_SW||` | 3.97464 | 3.97324 |
| Exposant de l'erreur spectrale SW | 3.97464 | 3.94722 |
| Erreur opérateur SW à `vL=0.01` | `1.24405e-7` | `1.31764e-7` |
| Erreur SW / signal SW impair au même point | 0.003266 | 0.003363 |
| `|t_even/t_odd|` exact au même point | 2.50098 | 2.44268 |
| `||[H_eff,G_L]||` | `2.69218e-4` | `2.72523e-4` |
| `||P_low[H,G_L]P_low||` | `2.69152e-4` | `2.73507e-4` |
| `||P_low[H,G_R]P_low||` | `2.69161e-4` | `2.72355e-4` |
| Maximum projeté / signal impair exact | 7.07067 | 6.98551 |
| Norme de toute la composante non invariante / signal exact | 3.53608 | 3.48019 |

La violation ne provient pas exclusivement des états à deux particules :
le bloc `N=1` atteint déjà le maximum projeté rapporté. Les contrôles à
`lambda=0` annulent le signal impair à la précision numérique ; inverser
`lambda` inverse son signe. Couper un tunnel annule le hopping croisé.

La hiérarchie a une explication analytique. À `Omega=0`, au second ordre,
`|t_even/t_odd|=Delta/|lambda|>1` dès que les deux détunings sont positifs.
Réduire `v` ne change donc pas la sélectivité. Même à couplage fini, le
hopping exact dans chaque canal neutre est

```text
t_z = vL*vR * 2/(D_z + sqrt(D_z^2+4*s))
D_z = Delta+z*lambda > 0, s=vL^2+vR^2.
```

Les deux canaux ont le même signe : leur somme dépasse en amplitude leur
différence. Le hopping pair domine donc aussi dans ce downfolding exact
statique. Cette obstruction vise le modèle à **un médiateur positif**, sans
contre-termes, et les générateurs enregistrés. Elle ne constitue pas un
no-go pour Phase 9 ou pour une architecture symétrique à deux chemins.

## Reproduction et traçabilité

Depuis la racine du dépôt, Python >=3.10 et NumPy suffisent :

```powershell
python experiments/phase9/test_neutral_link.py
python experiments/phase9/run_phase9a_neutral_link.py
python SMOKE_TEST.py
python scripts/verify_public_results.py
```

- [Contrat et seuils](../../../experiments/phase9/contract.json)
- [Construction et méthodes](../../../experiments/phase9/neutral_link.py)
- [Expérience](../../../experiments/phase9/run_phase9a_neutral_link.py)
- [Contrôles indépendants](../../../experiments/phase9/test_neutral_link.py)
- [Résultats JSON complets](../../../results/phase9/neutral_link_audit.json)

Le JSON conserve les paramètres, dimensions, spectres par charge, matrices
microscopiques et réduites, isométries, 64 coefficients, commutateurs,
tolérances, conditions de succès/échec, versions Python/NumPy, commit de base
et SHA-256 des sources Phase 9 utilisées. Le commit de provenance est celui
présent **au lancement** ; les empreintes identifient les nouveaux fichiers
qui n'étaient pas encore commités. La répétition du calcul peut changer cette
métadonnée Git sans changer les résultats physiques.

L'exécution retourne zéro si la validation numérique passe. Elle indique
séparément `NEGATIVE_CONTROL_SINGLE_MEDIATOR` pour la symétrie : un contrôle
négatif attendu n'est ni un plantage numérique ni un échec de Phase 9.
Les prochaines étapes sont explicitement non exécutées.

Limite des conclusions : ni jauge réalisée, ni code protégé, ni ordre
topologique, ni défaut, fusion, tresse non abélienne ou réalisation matérielle.
Le résultat utile est une brique conditionnelle dérivée et un contrôle
négatif exhaustif de sa sélectivité et de sa symétrie.
