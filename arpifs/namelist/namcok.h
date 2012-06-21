C--------------------------------------------------------------------
C  NA NAMCOK : contient les coefficients de rejet utilises lors des
C  ---------   differents controles des observations (par rapport a
C              l'ebauche et coherence spatiale)
C
C  Auteurs   : Ph. Caille   09/92
C              V. Casse     07/93  11/95
C              Ph. Caille   03/96
C--------------------------------------------------------------------
C
C  RCxxyy : coef. de rejet pour le parametre "xx" du type d'OBS "yy"
C
      REAL       RCZSY  , RCZDR  , RCZTP  , RCZST
      REAL       RCTSY  , RCTDR  , RCTTP
      REAL       RCVSY  , RCVAI  , RCVSB  , RCVDR  , RCVTP  , RCVPL
      REAL       RCHSY  , RCHTP  , RCHST
      REAL       RCSTSY , RCSTDR 
      REAL       RCSNSY
C
      NAMELIST / NAMCOK / RCZSY,RCZDR,RCZTP,RCZST,
     S                    RCTSY,RCTDR,RCTTP,
     S                    RCVSY,RCVAI,RCVSB,RCVDR,RCVTP,RCVPL,
     S                    RCHSY,RCHTP,RCHST,
     S                    RCSTSY,RCSTDR,
     S                    RCSNSY
