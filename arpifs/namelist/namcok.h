!--------------------------------------------------------------------
!  NA NAMCOK : contient les coefficients de rejet utilises lors des
!  ---------   differents controles des observations (par rapport a
!              l'ebauche et coherence spatiale)
!--------------------------------------------------------------------

!  RCxxyy : coef. de rejet pour le parametre "xx" du type d'OBS "yy"

REAL_B ::       RCZSY  , RCZDR  , RCZTP  , RCZST
REAL_B ::       RCTAI  , RCTTP
REAL_B ::       RCVAI  , RCVSB  , RCVTP  , RCVPL
REAL_B ::       RCHTP  , RCHST
REAL_B ::       RCSTSY , RCSTDR 
REAL_B ::       RCSNSY
REAL_B ::       RCT2SY , RCT2DR , RCT2TP
REAL_B ::       RCV1SY , RCV1DR , RCV1TP , RCV1PL
REAL_B ::       RCH2SY , RCH2TP

NAMELIST / NAMCOK / RCZSY,RCZDR,RCZTP,RCZST,&
                  &RCTAI,RCTTP,&
                  &RCVAI,RCVSB,RCVTP,RCVPL,&
                  &RCHTP,RCHST,&
                  &RCSTSY,RCSTDR,&
                  &RCSNSY,&
                  &RCT2SY,RCT2DR,RCT2TP,&
                  &RCV1SY,RCV1DR,RCV1TP,RCV1PL,&
                  &RCH2SY,RCH2TP
!-------------------------------------------------------------------------------------
