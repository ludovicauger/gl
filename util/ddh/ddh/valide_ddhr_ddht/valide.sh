#!/bin/ksh
# --------------------------------------------------------------
# 
# --------------------------------------------------------------
# Sujet:
# Methode:
# Externes:
# Auteur:   2004-06, J.M. Piriou.
# Modifications:
# --------------------------------------------------------------
# En entrée:
# En sortie:
# --------------------------------------------------------------
proc=$(basename $0) # nom de la présente procédure.
dirloc=`pwd` # chemin du répertoire local.
pref=$dirloc/.$proc.tmp.$RANDOM # préfixe des fichiers temporaires.
#
#-----------------------------------------------
# Exécution.
#-----------------------------------------------
#
ddhr=ddhr ; ddht=ddht
#ddhr=xr26t1_ddhr-op6.02.L0209.x.exe ; ddht=xr26t1_ddht-op6.02.L0209.x.exe ; gget $ddhr ; gget $ddht

rm -f cum*
$ddhr dhfzoarpe+0006.r0
$ddht -cSOMME_PONDEREE -1dhfzoarpe+0006.r0 -2dhfzoarpe+0006.r6 -scum2
$ddhr cum2
$ddht -cSOMME_PONDEREE -1cum2 -2dhfzoarpe+0006.r12 -scum3
$ddhr cum3
$ddht -cSOMME_PONDEREE -1cum3 -2dhfzoarpe+0006.r18 -scum4
$ddhr cum4
