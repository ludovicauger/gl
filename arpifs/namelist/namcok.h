!--------------------------------------------------------------------
!  NA NAMCOK : contient les coefficients de rejet utilises lors des
!  ---------   differents controles des observations (par rapport a
!              l'ebauche et coherence spatiale)
!
!  Auteurs   : Ph. Caille   09/92
!              V. Casse     07/93  11/95
!              Ph. Caille   03/96
!--------------------------------------------------------------------
!
!  RCxxyy : coef. de rejet pour le parametre "xx" du type d'OBS "yy"
!
      REAL       RCZSY  , RCZDR  , RCZTP  , RCZST
      REAL       RCTSY  , RCTDR  , RCTTP
      REAL       RCVSY  , RCVAI  , RCVSB  , RCVDR  , RCVTP  , RCVPL
      REAL       RCHSY  , RCHTP  , RCHST
      REAL       RCSTSY , RCSTDR 
      REAL       RCSNSY
!
      NAMELIST / NAMCOK / RCZSY,RCZDR,RCZTP,RCZST,
     &                    RCTSY,RCTDR,RCTTP,
     &                    RCVSY,RCVAI,RCVSB,RCVDR,RCVTP,RCVPL,
     &                    RCHSY,RCHTP,RCHST,
     &                    RCSTSY,RCSTDR,
     &                    RCSNSY
