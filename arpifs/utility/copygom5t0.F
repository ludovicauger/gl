      SUBROUTINE COPYGOM5T0

!     *COPYGOM5T0* - Copy model variables at obs points .

!     Purpose : Copy model equivalents from 5 arrays to 0 arrays
!     ---------

!     Interface : CALL COPYGOM5T0
!     -----------

!     Explicit arguments :  None
!     -------------------- 


!     Implicit arguments : 
!     --------------------
!         Input : GOMU5, GOMV5, etc arrays in common YOMMVO
!        Output : GOMU, GOMV, etc arrays in common YOMMVO

!     Externals : None. Called from CNT4AD.
!     -----------

!     Method : 
!     --------

!     Author : Mats Hamrud *ECMWF*
!     --------

!     Modifications :
!     ---------------
!     97-02-25 Original
!    ERIK ANDERSSON 97-11-14: GOM-variables more flexible
!    -------------------------------------------------------------------

      USE YOMMVO   , ONLY :
     &            GOMU     ,GOMV     ,GOMT     ,GOMQ     ,
     &            GOMO3    ,GOMCLW   ,GOMCIW   ,GOMCC    ,
     &            GOMU5    ,GOMV5    ,GOMT5    ,GOMQ5    ,
     &            GOMO35   ,GOMCLW5  ,GOMCIW5  ,GOMCC5   ,
     &            GOSP     ,GOSTS    ,
     &            GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,GOSP5    ,
     &            GOSTS5   ,GOSWS5   ,GOSSN5   ,GOSZ05   ,GOSWL5   ,
     &            GSMU     ,GSMV     ,GSMT     ,GSMQ     ,
     &            GSMO3    ,GSMCLW   ,GSMCIW   ,GSMCC    ,
     &            GSMU5    ,GSMV5    ,GSMT5    ,GSMQ5    ,
     &            GSMO35   ,GSMCLW5  ,GSMCIW5  ,GSMCC5   ,
     &            GSSP     ,GSSTS    ,
     &            GSSWS    ,GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,
     &            GSSVL    ,GSSP5    ,GSSTS5   ,GSSWS5   ,GSSSN5   ,
     &            GSSZ05   ,GSSWL5   ,GSSUL5   ,GSSVL5   ,GSCU     ,
     &            GSCV     ,GSCT     ,GSCQ     ,GSCPS    ,GSCTS    ,
     &            GSCZ0    ,GSCU5    ,GSCV5    ,GSCT5    ,GSCQ5    ,
     &            GSCPS5   ,GSCTS5   ,GSCZ05   ,
     &            LGOMU    ,LGOMV    ,LGOMT    ,LGOMQ    ,
     &            LGOMO3   ,LGOMCLW  ,LGOMCIW  ,LGOMCC   ,
     &            LGSMU    ,LGSMV    ,LGSMT    ,LGSMQ    ,
     &            LGSMO3   ,LGSMCLW  ,LGSMCIW  ,LGSMCC   

      IMPLICIT LOGICAL(L)



!           1. Copy model variables for conventional obs operators
      IF(LGOMU) GOMU(:,:) = GOMU5(:,:)
      IF(LGOMV) GOMV(:,:) = GOMV5(:,:)
      IF(LGOMT) GOMT(:,:) = GOMT5(:,:)
      IF(LGOMQ) GOMQ(:,:) = GOMQ5(:,:)
      IF(LGOMO3) GOMO3(:,:) = GOMO35(:,:)
      IF(LGOMCLW) GOMCLW(:,:) = GOMCLW5(:,:)
      IF(LGOMCIW) GOMCIW(:,:) = GOMCIW5(:,:)
      IF(LGOMCC) GOMCC(:,:) = GOMCC5(:,:)
      GOSP(:) = GOSP5(:)
      GOSTS(:) = GOSTS5(:)
      GOSWS(:) = GOSWS5(:)
      GOSSN(:) = GOSSN5(:)
      GOSZ0(:) = GOSZ05(:)
      GOSWL(:) = GOSWL5(:)

!           Copy model variables for SATEM/TOVS obs operators

      IF(LGSMU) GSMU(:,:) = GSMU5(:,:)
      IF(LGSMV) GSMV(:,:) = GSMV5(:,:)
      IF(LGSMT) GSMT(:,:) = GSMT5(:,:)
      IF(LGSMQ) GSMQ(:,:) = GSMQ5(:,:)
      IF(LGSMO3) GSMO3(:,:) = GSMO35(:,:)
      IF(LGSMCLW) GSMCLW(:,:) = GSMCLW5(:,:)
      IF(LGSMCIW) GSMCIW(:,:) = GSMCIW5(:,:)
      IF(LGSMCC) GSMCC(:,:) = GSMCC5(:,:)
      IF(.NOT.LGSMU) GSSUL(:) = GSSUL5(:)
      IF(.NOT.LGSMV) GSSVL(:) = GSSVL5(:)
      GSSP(:) = GSSP5(:)
      GSSTS(:) = GSSTS5(:)
      GSSWS(:) = GSSWS5(:)
      GSSSN(:) = GSSSN5(:)
      GSSZ0(:) = GSSZ05(:)
      GSSWL(:) = GSSWL5(:)

!         Copy model variables for Scatterometer obs operators

      GSCU(:) = GSCU5(:)
      GSCV(:) = GSCV5(:)
      GSCT(:) = GSCT5(:)
      GSCQ(:) = GSCQ5(:)
      GSCPS(:) = GSCPS5(:)
      GSCTS(:) = GSCTS5(:)
      GSCZ0(:) = GSCZ05(:)

      RETURN
      END SUBROUTINE COPYGOM5T0






