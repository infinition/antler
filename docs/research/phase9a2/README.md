# Phase 9A.2 — résultat du lien neutre à deux chemins

## Décision

**La cancellation par interférence est établie et la symétrie microscopique
combinée est exacte. Le test asymptotique demandé passe à Omega=0 et échoue
à Omega fixé non nul pour les générateurs microscopiques sans échange.**
Ces deux conclusions portent sur des opérateurs différents et ne se contredisent pas.

Phase 9A reste intacte au commit 2aceb0e. Ce dossier est indépendant.
Aucune optimisation, aucun réseau multi-liens et aucune Phase 9B ne sont réalisés.

## Les trois niveaux de symétrie

| Niveau | Opérateur testé | Résultat |
|---|---|---|
| Microscopique complet, 32D | C=(-1)^nR tau_x E, où E échange les médiateurs | [H,C]=0, pour Omega=0 et 0.07 |
| Hamiltonien réduit exact, 8D | C0=Z_R I_L X_tau | [H_eff,C0] nul numériquement ; exclusion des 32 Paulis impairs |
| Générateurs nus dans le repère effectif | G_L|P0, G_R|P0 | epsilon_bare au plancher numérique aux deux champs |
| Générateurs microscopiques transportés par SW | G_SW2=P0 exp(S) G_i exp(-S) P0 à l'ordre deux | epsilon_dressed en v^4 à Omega=0 ; en v^2 à Omega=0.07 |
| Transport exact des mêmes générateurs microscopiques | W^dag G_i W | confirme les deux lois et le test principal R_G |

Le résultat n'est donc **pas** le scénario « générateur nu mauvais, générateur
habillé réparé ». Le générateur nu dans le repère effectif représente la
symétrie exacte C, tandis que le générateur microscopique sans échange,
transporté par SW, représente une autre observable. Les intervertir
remplacerait le test principal demandé.

Les matrices explicites de C, les tests de ses actions sur m_+, m_-, tau_z,
bL et bR, les matrices G_SW2 et G_exact, et leurs commutateurs figurent
dans les résultats JSON. C est unitaire et involutif ; ses transformations
sont m_+ -> m_-, tau_z -> -tau_z, bR -> -bR et bL -> bL.
Le simple échange des médiateurs seul ne commute pas avec H.

## Dérivation et sélection à tous ordres

Pour les chemins (vL,vR) et (vL,-vR), de détunings
Delta+lambda*tau_z et Delta-lambda*tau_z, la dérivation statique donne

```text
D = Delta^2-lambda^2
H_SW = -2*Delta/D*(vL^2*nL+vR^2*nR)
       +2*lambda*vL*vR/D*tau_z*T
T = bL^dag*bR+h.c.

t_even = 0
t_odd  = -2*lambda*vL*vR/D
mu_odd,L = mu_odd,R = 0
```

Les shifts pairs restent présents. À Omega non nul, des shifts tau_x
apparaissent aussi, mais le hopping pair et les shifts tau_z s'annulent
toujours au second ordre. La dérivation non commutante complète et celle
du générateur SW sont dans [DERIVATION.md](DERIVATION.md).

Les 64 mots de Pauli sont classés par parité sous C0 : 32 pairs, 32 impairs.
T, tau_z*nL et tau_z*nR sont impairs ; tau_z*T est pair.
La projection polaire respecte C W=W C0. Cette identité et l'invariance de
H démontrent la sélection **au-delà du second ordre**, dans le sous-espace
isolé considéré. La diagonalisation exacte vérifie que les coefficients
interdits restent au bruit numérique. Aucun exposant n'est attribué aux
coefficients indiscernables de zéro.

## Convergence et champ transverse

Paramètres enregistrés : Delta=1, lambda=0.4, vL=v, vR=0.8v ;
v=0.08,0.04,0.02,0.01,0.005, séparément à Omega=0 et 0.07.
Les ajustements utilisent les trois points les plus perturbatifs, comme
prévu au contrat, sans ajustement de paramètres physiques.

Avant cette série, quatre points de préflight ont validé indépendamment
la formule analytique SW, le solveur de Sylvester, le downfolding polaire
et les équations propres du Schur dépendant de l'énergie.
En divisant v par deux, l'erreur exacte–SW est divisée par environ 15.94.

| Observable | Omega=0 | Omega=0.07 |
|---|---:|---:|
| Exposant de t_odd | 1.99802 | 1.99792 |
| Exposant de l'erreur exacte–SW | 3.99695 | 3.99653 |
| Exposant de epsilon_bare | sous résolution | sous résolution |
| Exposant de epsilon_SW-dressed, G_L | 3.99767 | 1.99820 |
| Exposant de epsilon_SW-dressed, G_R | 3.99824 | 1.99659 |
| Exposant du maximum epsilon_exact-dressed | 3.99572 | 1.99362 |
| Exposant de R_G | 1.99770 | -0.00430, plateau |
| R_G à v=0.005 | 0.00011902 | 0.37984883 |
| Erreur du générateur SW par rapport au transport exact | ordre quatre | ordre quatre |

Les erreurs et ratios de chaque sommet sont enregistrés séparément.
Le bloc N=1 atteint déjà le maximum projeté : le diagnostic ne dépend pas
d'une contamination cachée d'un secteur à charge différente.

La limite du cas dynamique se dérive analytiquement à partir du générateur
SW, sans ajuster les points exacts :

```text
lim_(v->0) R_G(v)
  = 4*|Omega|*(Delta+2*|Omega|)/(Delta^2-lambda^2).
```

Elle vaut **0.38** au point transverse enregistré. Le terme
[H0|P0,delta G^(2)] explique ce résidu d'ordre deux.
La borne ne concerne pas [H,C], qui reste exactement nul. À Omega=0,
ce terme disparaît et le résidu projeté commence à l'ordre quatre.

## Contrôles négatifs

Tous sont appliqués après le préflight, sans optimiser les amplitudes.

| Contrôle | Effet vérifié |
|---|---|
| Phase relative retirée | le hopping pair réapparaît à l'ordre deux ; signal impair annulé |
| lambda=0 | signal impair absent ; R_G déclaré indéfini |
| Amplitude du deuxième chemin multipliée par 0.9 | hopping pair et shifts conditionnels réapparaissent à l'ordre deux |
| Détuning du deuxième médiateur porté à 1.1 | mêmes contaminations d'ordre deux |
| Même signe de lambda sur les deux chemins | rupture de C ; shifts conditionnels d'ordre deux, signal impair absent |
| Échange simple E versus échange combiné C | E seul échoue, C passe au point symétrique |

Les déséquilibres d'amplitude et de détuning donnent un R_G qui plafonne
également à Omega=0 : le mécanisme exige bien la symétrie des deux chemins.

## Reproduction

Python >=3.10 et NumPy suffisent depuis la racine du dépôt :

```powershell
python experiments/phase9a2/test_two_path.py
python experiments/phase9a2/run_audit.py --stage preflight
python experiments/phase9a2/run_audit.py --stage full
```

Le mode full revérifie le préflight et s'arrête en cas d'échec avant toute
série. Le code de sortie zéro indique la validité numérique et la réussite
des contrôles négatifs, pas une promotion automatique de l'architecture.
Les décisions asymptotiques statique et transverse sont séparées.

- [Contrat, paramètres et empreintes de 9A](../../../experiments/phase9a2/contract.json)
- [Hamiltonien et méthodes](../../../experiments/phase9a2/two_path.py)
- [Exécution](../../../experiments/phase9a2/run_audit.py)
- [Tests indépendants](../../../experiments/phase9a2/test_two_path.py)
- [Préflight exact](../../../results/phase9a2/preflight.json)
- [Séries et contrôles complets](../../../results/phase9a2/two_path_audit.json)

Les JSON conservent commits, empreintes des sources, versions, paramètres,
dimensions, tolérances, spectres, décompositions complètes, générateurs,
lois d'échelle et critères de décision. Les six fichiers gelés de 9A sont
comparés à leurs identifiants Git enregistrés, après normalisation des fins
de ligne ; aucune sortie de 9A n'est régénérée par cette expérience.

## Frontière de conclusion

Il s'agit d'une brique microscopique locale et d'un résultat de symétrie,
sans preuve de code protégé, de comportement multi-liens, de phase
topologique, de défauts ou d'opération non abélienne.
Le cas statique franchit le test local demandé. Le cas transverse ne franchit
pas ce même test pour les G_i microscopiques sans échange, même si C reste
une vraie symétrie. Toute utilisation de cette dernière sur plusieurs liens
devra faire l'objet d'une décision et d'un audit distincts.
