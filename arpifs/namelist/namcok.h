!--------------------------------------------------------------------
!  NA NAMCOK : contient les coefficients de rejet utilises lors des
!  ---------   differents controles des observations (par rapport a
!              l'ebauche et coherence spatiale)

!  Auteurs   : Ph. Caille   09/92
!              V. Casse     07/93  11/95
!              Ph. Caille   03/96
!--------------------------------------------------------------------

!  RCxxyy : coef. de rejet pour le parametre "xx" du type d'OBS "yy"

REAL_B ::       RCZSY  , RCZDR  , RCZTP  , RCZST
REAL_B ::       RCTSY  , RCTDR  , RCTTP
REAL_B ::       RCVSY  , RCVAI  , RCVSB  , RCVDR  , RCVTP  , RCVPL
REAL_B ::       RCHSY  , RCHTP  , RCHST
REAL_B ::       RCSTSY , RCSTDR 
REAL_B ::       RCSNSY

NAMELIST / NAMCOK / RCZSY,RCZDR,RCZTP,RCZST,&
                   &RCTSY,RCTDR,RCTTP,&
                   &RCVSY,RCVAI,RCVSB,RCVDR,RCVTP,RCVPL,&
                   &RCHSY,RCHTP,RCHST,&
                   &RCSTSY,RCSTDR,&
                   &RCSNSY
