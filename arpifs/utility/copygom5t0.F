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
!    -------------------------------------------------------------------

      USE YOMMVO   , ONLY : GOMU     ,GOMV     ,GOMT     ,GOMQ     ,
     &            GOMCLW   ,GOMCC    ,GOMU5    ,GOMV5    ,GOMT5    ,
     &            GOMQ5    ,GOMCLW5  ,GOMCC5   ,GOSP     ,GOSTS    ,
     &            GOSWS    ,GOSSN    ,GOSZ0    ,GOSWL    ,GOSP5    ,
     &            GOSTS5   ,GOSWS5   ,GOSSN5   ,GOSZ05   ,GOSWL5   ,
     &            GSMT     ,GSMQ     ,GSMCLW   ,GSMCC    ,GSMT5    ,
     &            GSMQ5    ,GSMCLW5  ,GSMCC5   ,GSSP     ,GSSTS    ,
     &            GSSWS    ,GSSSN    ,GSSZ0    ,GSSWL    ,GSSUL    ,
     &            GSSVL    ,GSSP5    ,GSSTS5   ,GSSWS5   ,GSSSN5   ,
     &            GSSZ05   ,GSSWL5   ,GSSUL5   ,GSSVL5   ,GSCU     ,
     &            GSCV     ,GSCT     ,GSCQ     ,GSCPS    ,GSCTS    ,
     &            GSCU5    ,GSCV5    ,GSCT5    ,GSCQ5    ,GSCPS5   ,
     &            GSCTS5

      IMPLICIT LOGICAL(L)



!           1. Copy model variables for conventional obs operators

      GOMU(:,:) = GOMU5(:,:)
      GOMV(:,:) = GOMV5(:,:)
      GOMT(:,:) = GOMT5(:,:)
      GOMQ(:,:) = GOMQ5(:,:)
      GOMCLW(:,:) = GOMCLW5(:,:)
      GOMCC(:,:) = GOMCC5(:,:)
      GOSP(:) = GOSP5(:)
      GOSTS(:) = GOSTS5(:)
      GOSWS(:) = GOSWS5(:)
      GOSSN(:) = GOSSN5(:)
      GOSZ0(:) = GOSZ05(:)
      GOSWL(:) = GOSWL5(:)

!           Copy model variables for SATEM/TOVS obs operators

      GSSUL(:) = GSSUL5(:)
      GSSVL(:) = GSSVL5(:)
      GSMT(:,:) = GSMT5(:,:)
      GSMQ(:,:) = GSMQ5(:,:)
      GSMCLW(:,:) = GSMCLW5(:,:)
      GSMCC(:,:) = GSMCC5(:,:)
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

      RETURN
      END SUBROUTINE COPYGOM5T0






