SUBROUTINE MATOPEN(KSMIN,KSMAX,PSTRET,KSTTYP)


#include "tsmbkind.h"

USE YOMLFI   , ONLY : LOPDIL   ,LOPROT
USE YOMLUN   , ONLY : NULOUT   ,NULNAM   ,NULDILA  ,NULCONT  ,NULROTC
USE YOMCT0   , ONLY : NCONF    ,N2DINI   ,LFPOS
USE YOMNMIA  , ONLY : LTRANS   ,LNOINI

#ifdef DOC

!**** *MATOPEN* - Routine to open rotation or contraction/dilatation matrixes
!                 Sous-programme d'ouverture des matrices de rotation ou de
!                 contraction et dilatation, permettant la specification, via
!                 NAMLFI, de quelques caracteristiques des fichiers associes.

!     Purpose / But
!     -------------
!           Open MATROTC, MATCONT, MATDILA / Ouvre MATROTC, MATCONT, MATDILA

!**   Interface
!     ---------
!        *CALL* *MATOPEN(KSMIN,KSMAX,PSTRET,KSTTYP)*   (SU0YOMB)

!        Explicit arguments / Arguments explicites :
!        -----------------------------------------
!          INPUT:
!            KSMIN  : working truncature on transformed sphere
!                     troncature de travail sur la sphere transformed
!            KSMAX  : truncature on real sphere
!                     troncature sur la sphere reelle
!            PSTRET : stretching factor
!                     facteur d'etirement
!            KSTTYP : tilting (1->no 2->yes)
!                     basculement (1->non 2->oui)

!        Implicit arguments / Arguments implicites :  Namelist NAMLFI
!        -----------------------------------------

!     Externals / Sous-programmes appeles
!     -----------------------------------
!        SULFI, LFIAFM, LFIOUV

!     Reference
!     ---------
!        Note de travail ARPEGE n12 et additifs

!     Author / Auteur
!     ---------------
!        D. Giard  *METEO-FRANCE*

!     Modifications
!     -------------
!        Original    : 94-07-26
!        D. Giard    : 94-12-22 extension simple au cas de Full-Pos
!        K. YESSAD   : 99-04-14 compute adequate defaults for granularity
!                      factors in SULFI + some cleaning. 
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


! * DUMMY:
INTEGER_M,INTENT(IN) :: KSMIN
INTEGER_M,INTENT(IN) :: KSMAX
REAL_B,INTENT(IN)    :: PSTRET
INTEGER_M,INTENT(IN) :: KSTTYP

! * LOCAL INTEGER SCALARS
INTEGER_M :: IARI, IARP, IFACTD, IFACTR, INIMES, IREP

! * LOCAL LOGICAL SCALARS
LOGICAL :: LLDIL, LLFPOS, LLIMST, LLROT


!     ------------------------------------------------------------------

!        1.  Check / Conditions d'ouverture
!        ----------------------------------


! Contraction / Dilatation
LLDIL = ABS(PSTRET-_ONE_) >= 1.E-14_JPRB .AND.&
  &( .NOT.(LNOINI.OR.LTRANS) .OR.&
&((NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.NCONF == 421.OR.&
  &NCONF == 521.OR.NCONF == 621.OR.NCONF == 821).AND.N2DINI == 1) )
LLFPOS=  ABS(PSTRET-_ONE_) >= 1.E-14_JPRB .AND. LFPOS

! Rotation
LLROT = KSTTYP /= 1.AND.&
  &( .NOT.(LNOINI.OR.LTRANS) .OR.&
&((NCONF == 201.OR.NCONF == 121.OR.NCONF == 321.OR.NCONF == 421.OR.&
  &NCONF == 521.OR.NCONF == 621.OR.NCONF == 821).AND.N2DINI == 1) )

! ------------------------------------------------------------------

!*       2.  Read NAMLFI and opens matrices/ Lecture de NAMLFI + ouverture
!        ------------------------------------------------------------------

IF (LLDIL .OR. LLROT .OR. LLFPOS) THEN

! * 2.1: reads NAMLFI, computes IFACTD (=NFACTD) and IFACTR (=NFACTR).

  CALL SULFI(NULNAM,NULOUT,KSMIN,KSMAX,PSTRET,LLIMST,INIMES,IFACTD,IFACTR)

! * 2.2: opens matrices.

  IF (LLDIL .AND. LOPDIL) THEN
    IARP= KSMIN+1
    CALL LFIAFM(IREP,NULDILA,IFACTD)
    CALL LFIOUV(IREP,NULDILA,.TRUE.,'MATDILA','UNKNOWN',.TRUE.,&
     &LLIMST,INIMES,IARP,IARI)
    WRITE(NULOUT,'(A)')&
     &' OUVERTURE DE LA MATRICE DE DILATATION / MATDILA OPENED'
    CALL LFIAFM(IREP,NULCONT,IFACTD)
    CALL LFIOUV(IREP,NULCONT,.TRUE.,'MATCONT','UNKNOWN',.TRUE.,&
     &LLIMST,INIMES,IARP,IARI)
    WRITE(NULOUT,'(A)')&
     &' OUVERTURE DE LA MATRICE DE CONTRACTION / MATCONT OPENED'
  ENDIF

  IF (LLROT .AND. LOPROT) THEN
    IARP= 2*KSMAX
    CALL LFIAFM(IREP,NULROTC,IFACTR)
    CALL LFIOUV(IREP,NULROTC,.TRUE.,'MATROTC','UNKNOWN',.TRUE.,&
     &LLIMST,INIMES,IARP,IARI)
    WRITE(NULOUT,'(A)')&
     &' OUVERTURE DE LA MATRICE DE ROTATION / MATROTC OPENED'
  ENDIF

ENDIF

! ------------------------------------------------------------------

RETURN
END SUBROUTINE MATOPEN
