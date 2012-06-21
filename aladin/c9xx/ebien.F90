SUBROUTINE EBIEN (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGLG     ,NDGSAG    ,NDGENG    ,NDLON    ,&
 & NDLSM    ,NDGUNG    ,NDGUXG    ,NDLUNG    ,NDLUXG  

#ifdef DOC
!**** *EBIEN*

!     PURPOSE
!     -------
!     Biperiodicize LAM (C+I) field PS and call FAIENC
!     Biperiodicisation d'un champs C+I
!                       et stockage pt de grille (C+I+E)

!**   INTERFACE
!     ---------

!     CALL EBIEN (KREP,KNUM,CDPREF,KNIVAU,CDSUFF,PS,KULOUT)
!    Arguments : KREP   (Sortie) ==> Code-reponse de FAIENC;
!                KNUM   (Entree) ==> Numero de l'unite logique;
!                CDPREF (Entree) ==> Prefixe eventuel du nom d'article;
!                KNIVAU (Entree) ==> Niveau vertical eventuel;
!                CDSUFF (Entree) ==> Suffixe eventuel du nom d'article;
!    ( Tableau ) PS     (Entree) ==> Valeurs REELLES du champ sur C+I
!                KULOUT (Entree) ==> Std output file unit

!     METHOD
!     ------

!     EXTERNALS
!     ---------
!     ETIBIHI
!     FAIENC

!     AUTHORS
!     -------
!     L. Gerard 4/06/1997

!     MODIFICATIONS
!     A. Bogatchev 02-03-21: cleaning of lbipx,lbpy
!     A. Bogatchev 02-04-09: introducing NDGLG, NDSAG, NDEGENG et c.
!     -------------
#endif
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!---------------------------------------------------------------------
! INCLUDES
!---------------------------------------------------------------------
!---------------------------------------------------------------------
! ARGUMENTS
!---------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM)               :: KREP ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KNUM ! UNDETERMINED INTENT
CHARACTER                        :: CDPREF*(*) ! UNDETERMINED INTENT
INTEGER(KIND=JPIM)               :: KNIVAU ! UNDETERMINED INTENT
CHARACTER                        :: CDSUFF*(*) ! UNDETERMINED INTENT
REAL(KIND=JPRB)   ,INTENT(IN)    :: PS((NDGUXG-NDGUNG+1)*(NDLUXG-NDLUNG+1)) 
INTEGER(KIND=JPIM)               :: KULOUT ! UNDETERMINED INTENT
!---------------------------------------------------------------------
! LOCALS
!---------------------------------------------------------------------
REAL(KIND=JPRB) :: ZWR(NDLON*NDGLG),ZWP(0:NDLSM,NDGSAG:NDGENG)
LOGICAL :: LLCOSP

INTEGER(KIND=JPIM) :: INDEX, INX, INY, J, JJ, JX, JY

REAL(KIND=JPRB) :: ZMAXI, ZMINI
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "etibihi.intfb.h"

!---------------------------------------------------------------------
!* Initializations

IF (LHOOK) CALL DR_HOOK('EBIEN',0,ZHOOK_HANDLE)
LLCOSP=.FALSE.
ZMAXI= -1E30_JPRB
ZMINI=  1E30_JPRB

DO J=1,NDGLG*NDLON
  ZWR(J)= 0.0_JPRB
ENDDO

DO JJ=NDGSAG,NDGENG
  DO J=0,NDLSM
    ZWP(J,JJ)= 0.0_JPRB
  ENDDO
ENDDO

!* Transfert

INDEX=0
INY=NDGUXG-NDGUNG+1
INX=NDLUXG-NDLUNG+1
DO JY=1,INY
  DO JX=1,INX
    ZWP(JX+NDLUNG-1,JY+NDGUNG-1)=PS(INDEX+JX)
    IF(ZMAXI < PS(INDEX+JX)) ZMAXI=PS(INDEX+JX)
    IF(ZMINI > PS(INDEX+JX)) ZMINI=PS(INDEX+JX)
  ENDDO
  INDEX=INDEX+INX
ENDDO

WRITE(KULOUT,*) ' EBIEN: SAVING ',CDPREF,CDSUFF
WRITE(KULOUT,*) ' => MAXIMUM VALUE: ',ZMAXI,' MINIMUM VALUE: ',ZMINI

!* Biperiodicization.

CALL ETIBIHI(NDLUNG,NDLON,NDGUNG,NDGLG,1,NDLUXG,NDGUXG,0,NDLSM,&
 & NDGSAG,NDGENG,ZWP,.TRUE.,.TRUE.,KULOUT)  

INDEX=0
DO JY=1,NDGLG
  DO JX=1,NDLON
    ZWR(INDEX+JX)=ZWP(JX,JY)
  ENDDO
  INDEX=INDEX+NDLON
ENDDO

!* Writing

CALL FAIENC(KREP,KNUM,CDPREF,KNIVAU,CDSUFF,ZWR,LLCOSP)

IF (LHOOK) CALL DR_HOOK('EBIEN',1,ZHOOK_HANDLE)
END SUBROUTINE EBIEN
