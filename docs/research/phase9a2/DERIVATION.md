# Phase 9A.2 : dérivation et contrat antérieurs aux calculs

Le contrôle 9A à un médiateur est gelé au commit 2aceb0e.
Cette branche indépendante ne l'importe ni ne le modifie.

## Hamiltonien proposé

Deux modes médiateurs hard-core de charge un m_+, m_-, un qubit neutre tau,
deux sites de matière hard-core L,R. Les médiateurs peuvent être occupés
simultanément : aucun blocage supplémentaire n'est supposé.

H0 = (Delta+lambda*tau_z)n_+ + (Delta-lambda*tau_z)n_- - Omega*tau_x.
V = -[vL bL^dag(m_+ + m_-) + vR bR^dag(m_+ - m_-) + h.c.].

Le signe opposé du tunnel droit est une phase relative pi entre les chemins,
pas un hopping habillé imposé. Les couplages densité opposés +/-lambda,
l'égalité des détunings et les amplitudes appariées sont des ressources
microscopiques nouvelles, explicitement déclarées.

P0 impose n_+=n_-=0. N=nL+nR+n_++n_- est conservé ; tau est neutre.
On conserve la représentation hard-core du dépôt, sans corde statistique
supplémentaire. Le secteur N=1 seul ne suffit pas : le calcul complet est 32D,
avec P0 de dimension 8, incluant N=0,1,2.

## Schrieffer–Wolff à Omega=0

Pour chaque chemin a, notons ses amplitudes g_La,g_Ra, son détuning
Delta_a et sa sensibilité lambda_a. Son opérateur de retour est

F_a = |g_La|^2 nL + |g_Ra|^2 nR
      + g_La g_Ra^* bL^dag bR + h.c. (h.c. uniquement pour le hopping).

Au second ordre H2 = -sum_a F_a/(Delta_a+lambda_a*tau_z).
Les shifts sont des modules carrés ; un signe de tunnel seul ne les annule
pas. L'inversion de lambda sur le deuxième chemin est indispensable.

Au point symétrique, D=Delta^2-lambda^2, A=vL^2*nL+vR^2*nR,
T=bL^dag*bR+h.c., et F_+=A+vL*vR*T, F_-=A-vL*vR*T. Donc

H_SW = -2*Delta/D*A + 2*lambda*vL*vR/D*tau_z*T.

Avec H_hop=-t_even*T-t_odd*tau_z*T :

t_even=0, t_odd=-2*lambda*vL*vR/D,
mu_odd,L=mu_odd,R=0.

Les shifts pairs -2*Delta*v_i^2/D subsistent et doivent être enregistrés.
Il n'y a aucun ajout de contre-terme.

## Champ neutre non commutant

Pour un chemin, la résolution hermitienne de A0*S-S*C0=B dans H0 donne

D_a=Delta_a^2-lambda_a^2, Q_a=D_a^2-4*Delta_a^2*Omega^2,
k0_a=-Delta_a*(D_a-4*Omega^2)/Q_a,
kx_a=2*lambda_a^2*Omega/Q_a, kz_a=lambda_a*D_a/Q_a.

H_SW=-Omega*tau_x+sum_a F_a*(k0_a I+kx_a tau_x+kz_a tau_z).

Au point symétrique k0,kx sont pairs en lambda et kz impair :

H_SW=-Omega*tau_x+2*A*(k0 I+kx tau_x)+2*vL*vR*kz*T*tau_z.

Le hopping pair et les shifts tau_z s'annulent donc aussi à cet ordre.
Les shifts tau_x ne s'annulent pas, mais commutent avec les Gauss candidats.

Le solveur numérique SW doit utiliser Q0 H0 Q0, et non Q0 H Q0 :
des tunnels entre secteurs à un et deux médiateurs existent dans Q0.
Les intégrer au dénominateur ne serait plus un calcul indépendant d'ordre deux.

## Deux notions de symétrie à distinguer

Les observables principales gardent les générateurs de 9A :
G_L=(-1)^nL*tau_x, G_R=(-1)^nR*tau_x, identité sur les médiateurs.
On mesure [H_eff,G_i|P0] et W^dag[H,G_i]W dans le repère polaire canonique.

La cancellation de [H2,G_i|P0] ne suffit PAS, à Omega non nul, pour conclure
que le deuxième commutateur est O(v^4). Avec S=O(v),

G_i,eff = G_i|P0 - {S*S^dag,G_i|P0}/2 + S*G_i|Q0*S^dag + O(v^4).

Le terme [H0|P0, delta G_i^(2)] peut être O(v^2) à Omega fixé.
Il doit être calculé, pas omis. À Omega=0 il est nul et le premier résidu
possible du commutateur projeté est O(v^4). Le cas Omega=0.07 est donc un
audit séparé de cette limite et ne peut pas être validé par le seul cas statique.

Soit E l'échange physique des deux médiateurs et M=(-1)^(n_++n_-).
Les générateurs étendus candidats sont

Gtilde_L=G_L*M*E, Gtilde_R=G_R*E.

L'échange et tau_x inversent simultanément le signe de lambda ; la parité
de R restaure le signe du chemin antisymétrique. Ces générateurs doivent
commuter exactement avec H au point symétrique, être involutifs, et avoir
pour produit (-1)^N. Ils se réduisent aux G_i dans P0.
Leur audit est auxiliaire : ils ne remplacent jamais G_i dans R_G.
Le simple échange E seul n'est pas une symétrie pour lambda non nul.

## Séquence et limites

1. Enregistrer cette dérivation et le contrat JSON.
2. Vérifier aux petits points v=0.02,0.01 les formules SW, le Schur exact,
   les spectraux et l'erreur O(v^4). Arrêter si ces vérifications échouent.
3. Ensuite seulement, exécuter la série déterministe et les contrôles.
4. Rapporter séparément Omega=0 et Omega=0.07, sans optimisation.

Contrôles : retrait de la phase relative, lambda=0, amplitude du deuxième
chemin déséquilibrée, détunings asymétriques, même signe de lambda sur les
deux chemins (rupture de l'échange combiné), échange pur et échange combiné.
Le contrôle lambda=0 teste l'absence de signal ; R_G y est indéfini, pas nul.

Pas de lattice embedding, de Phase 9B ou d'interprétation en code protégé.
Même une cancellation exacte sur ce bloc ne certifie pas une réalisation
matérielle, un espace logique protégé ou une opération non abélienne.

## Complément : générateurs SW et limite analytique de R_G

Ce complément est dérivé après le premier préflight, sans modifier
l'architecture, les paramètres ou les seuils de décision.

La convention de transformation est U=exp(S_full), avec
S_full=[[0,s],[-s^dag,0]] et A0*s-s*C0=B. Elle annule
V_off+[S_full,H0]. Le générateur au second ordre utilisé est

G_SW2 = G_P - (s*s^dag*G_P+G_P*s*s^dag)/2 + s*G_Q*s^dag.

Un test indépendant compare cette formule à la matrice explicite
P0 exp(S_full) G exp(-S_full) P0. Leur écart est O(v^4).
Le transport exact est G_exact=W^dag G W dans le repère canonique.
On rapporte [H_eff,G_P], [H_eff,G_SW2] et [H_eff,G_exact] séparément,
ainsi que l'erreur G_SW2-G_exact. Aucun coefficient de G n'est ajusté.

C et G_R ont la même restriction C0=G_R|P0, mais sont des opérateurs
microscopiques différents : C échange les médiateurs. L'invariance exacte
implique C W = W C0 pour le downfolding polaire canonique, donc
[H_eff,C0]=0 exactement tant que le sous-espace bas reste isolé et attaché à
P0. Ainsi les 32 mots de Pauli impairs sous C0 sont interdits à tous ordres.
Cela ne rend pas [H_eff,W^dag G_R W] nul : le G_R microscopique sans échange
n'est pas une symétrie de H.

On peut calculer la limite du dernier ratio sans ajustement numérique.
Pour Delta>0, D=Delta^2-lambda^2>2*Delta*|Omega|, posons Q=D^2-4*Delta^2*Omega^2.
La solution neutre du Sylvester d'un chemin est

R_+ = r0 I + rx X + ry iY + rz Z,
r0=-Delta*(D-4*Omega^2)/Q,
rx=2*lambda^2*Omega/Q,
ry=2*Omega*Delta*lambda/Q,
rz=lambda*D/Q,
R_- = r0 I + rx X - ry iY - rz Z.

Dans le bloc N=1, les termes de delta G^(2) qui ne commutent pas avec
-Omega*tau_x sont, à un signe près dépendant du sommet,

4*vL*vR * [(r0*ry+rx*rz) X_matter*tau_z
           +/- (r0*rz+rx*ry) Y_matter*tau_y].

Les deux termes dans leur commutateur avec -Omega*tau_x commutent entre eux.
La norme du coefficient d'ordre deux est donc
8*|Omega*vL*vR|*(|r0*ry+rx*rz|+|r0*rz+rx*ry|).
Les secteurs N=0 et N=2 n'ajoutent pas de terme plus grand à cet ordre.

En divisant par |t_odd,SW|=2*|vL*vR*rz| on obtient

lim_(v->0) R_G(v) = 4*|Omega|*(Delta+2*|Omega|)/(Delta^2-lambda^2).

La formule vaut pour les chemins symétriques enregistrés avec signal impair
non nul. À Delta=1, lambda=0.4, Omega=0.07, cette limite vaut 0.38.
À Omega=0 elle est nulle ; le premier résidu est d'ordre quatre, testé
séparément. Elle n'est pas définie comme un test de signal lorsque lambda=0.

Cette obstruction concerne le transport des générateurs microscopiques G_i
sans échange, pour Omega fixé et non nul. Elle n'invalide pas la symétrie
microscopique exacte C ni la sélection de ses opérateurs effectifs.
Changer de générateur physique, faire varier Omega avec v, ou tenter une
extension à plusieurs liens serait une nouvelle étape, absente de cet audit.
