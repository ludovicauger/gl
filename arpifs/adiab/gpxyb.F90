#ifdef VPP
#endif
SUBROUTINE GPXYB(KPROMA,KSTART,KPROF,KFLEV,PVDELB,PVC &
    &,PRES,PDELP,PRDELP,PLNPR,PALPH,PRTGR &
    &,PRPRES,PRPP)

!**** *GPXYB* - Computes auxillary arrays

!     Purpose.
!     --------
!           COMPUTES AUXILLARY ARRAYS RELATED TO THE HYBRID COORDINATE

!**   Interface.
!     ----------
!        *CALL* *GPXYB(..)

!        Explicit arguments :
!        --------------------
!     KPROMA : dimensioning
!     KSTART : start of work
!     KPROF  : depth of work
!     KFLEV     : vert. dimensioning

!     PVDELB(KPROMA,0:KFLEV) : related to vert. coordinate        (input)
!     PVC   (KPROMA,0:KFLEV) :  "     "      "     "    "         (input)
!     PRES (KPROMA,0:KFLEV)  : HALF LEVEL PRESSURE                (input)
!     PDELP (KPROMA,KFLEV)   : PRESSURE DIFFERENCE ACROSS LAYERS  (output)
!     PRDELP(KPROMA,KFLEV)   : THEIR INVERSE                      (output)
!     PLNPR (KPROMA,KFLEV)   : LOGARITHM OF RATIO OF PRESSURE     (output)
!     PALPH (KPROMA,KFLEV)   : COEFFICIENTS OF THE HYDROSTATICS   (output)
!     PRTGR (KPROMA,KFLEV)   : FOR PRES. GRAD. TERM AND ENE. CONV.(output)
!                              ((rssavnabla prehyd/prehyd)_[layer]
!                              = prtgr_[layer] * (rssavnabla prehyds))
!     PRPRES(KPROMA,KFLEV)   : inverse of HALF LEVEL PRESSURE     (output)
!     PRPP  (KPROMA,KFLEV)   : inverse of PRES(J)*PRES(J-1)       (output)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.      None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-02-04
!        Modified : 94-10-11 by Radmila Bubnova: correction in the case
!                            of the other approximation of d (ln p).
!        Modified : 99-06-04 Optimisation   D.SALMOND
!        Modified : 02-03-08 K. YESSAD: consistent discretisations of
!                    "alpha" (PALPH) and "prtgr" (PRTGR)
!                    for finite element vertical discretisation
!                    to allow model to run with MF-physics and DDH.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDYN   , ONLY : NDLNPR   ,RHYDR0
USE YOMCST   , ONLY : RD       ,RCVD
USE YOMGEM   , ONLY : VETAH    ,VDELA  ,VAF  ,VBF
USE YOMCVER  , ONLY : LVERTFE

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KPROF
INTEGER_M :: KPROMA
INTEGER_M :: KSTART


REAL_B :: PRES(KPROMA,0:KFLEV)
REAL_B :: PVDELB(KFLEV),PVC(KFLEV)
REAL_B :: PDELP(KPROMA,KFLEV),PRDELP(KPROMA,KFLEV)
REAL_B :: PLNPR(KPROMA,KFLEV),PALPH (KPROMA,KFLEV)
REAL_B :: PRTGR(KPROMA,KFLEV)
REAL_B :: PRPRES(KPROMA,KFLEV),PRPP(KPROMA,KFLEV)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IFIRST, JLEV, JLON, JJ, JTEMP, JM

!     LOCAL REAL SCALARS
REAL_B :: ZTOPPRES, ZPRESF
REAL_B :: ZRPRES(KPROMA,2)

!     ------------------------------------------------------------------

!*       0.    Level to begin normal computations
!              ----------------------------------

! This is introduced to allow the use of GPXYB without the implicit
! assumption that the top level input for pressure is 0 hPa. This
! is used in the surface observation operators where you do not want
! to compute geopotential at all model levels.
! The first block if is for economy (no do loop start up) and the second
! for safety.
ZTOPPRES=0.1_JPRB
IF(PRES(KSTART,0) <= ZTOPPRES)THEN
  IFIRST=2
ELSE
  IFIRST=1
  DO JLON=KSTART,KPROF
    IF(PRES(JLON,0) <= ZTOPPRES)then
      IFIRST=2
      GOTO 11
    ENDIF
  ENDDO
  11 CONTINUE
ENDIF
!     ------------------------------------------------------------------

!*       1.    COMPUTES EVERYTHING.
!              --------------------


IF(NDLNPR == 0) THEN

  IF(LVERTFE) THEN
    DO JLEV=1,KFLEV
      DO JLON=KSTART,KPROF
        PDELP(JLON,JLEV)=VDELA(JLEV) + PVDELB(JLEV)*PRES(JLON,KFLEV)
        PRDELP(JLON,JLEV)=_ONE_/PDELP(JLON,JLEV)
        ZPRESF=VAF(JLEV) + VBF(JLEV)*PRES(JLON,KFLEV)
        PLNPR(JLON,JLEV)=PDELP(JLON,JLEV)/ZPRESF
        ! * PRTGR needed for DDH and option LVERCOR=T.
        !   for finite element vertical discretisation,
        !   "prtgr_[layer]" is simply B_[layer]/prehyd_[layer]
        PRTGR (JLON,JLEV)=VBF(JLEV)/ZPRESF
        ! * PALPH needed for MF physics:
        PALPH(JLON,JLEV)=(PRES(JLON,JLEV)-ZPRESF)/ZPRESF 
      ENDDO
    ENDDO
  ELSE
    JJ=1
    JM=2
    DO JLON=KSTART,KPROF
      ZRPRES(JLON,JM)=_ONE_/PRES(JLON,IFIRST-1)
    ENDDO
    DO JLEV=IFIRST,KFLEV
      DO JLON=KSTART,KPROF
        ZRPRES(JLON,JJ)=_ONE_/PRES(JLON,JLEV)
        PDELP (JLON,JLEV)=PRES(JLON,JLEV)-PRES(JLON,JLEV-1)
        PRDELP(JLON,JLEV)=_ONE_/PDELP(JLON,JLEV)
        PLNPR (JLON,JLEV)=LOG(PRES(JLON,JLEV)*ZRPRES(JLON,JM))
        PRPRES(JLON,JLEV)=ZRPRES(JLON,JJ)
        PALPH (JLON,JLEV)=_ONE_-PRES(JLON,JLEV-1)*PRDELP(JLON,JLEV)&
          &*PLNPR(JLON,JLEV)
        PRPP  (JLON,JLEV)=ZRPRES(JLON,JJ)*ZRPRES(JLON,JM)
        PRTGR (JLON,JLEV)=PRDELP(JLON,JLEV)&
          &*(PVDELB(JLEV)+PVC(JLEV)*PLNPR(JLON,JLEV)*PRDELP(JLON,&
          &JLEV))
      ENDDO
      JTEMP=JM
      JM=JJ
      JJ=JTEMP
    ENDDO
    DO JLEV=1,IFIRST-1
      DO JLON=KSTART,KPROF
        PDELP (JLON,JLEV)=PRES(JLON,JLEV)-PRES(JLON,JLEV-1)
        PRDELP(JLON,JLEV)=_ONE_/PDELP(JLON,JLEV)
        PLNPR (JLON,JLEV)=LOG(PRES(JLON,1)/ZTOPPRES)
        PRPRES(JLON,JLEV)=_ONE_/PRES(JLON,1)
        PALPH (JLON,JLEV)=RHYDR0
        PRPP  (JLON,JLEV)=_ONE_/(PRES(JLON,1)*ZTOPPRES)
        PRTGR (JLON,JLEV)=PRDELP(JLON,JLEV)*PVDELB(JLEV)
      ENDDO
    ENDDO
  ENDIF

ELSEIF(NDLNPR == 1) THEN
  IF(LVERTFE) THEN
    CALL ABOR1(' LVERTFE=.T. NOT COMPATIBLE WITH NDLNPR == 1')
  ENDIF

  DO JLEV=IFIRST,KFLEV
    DO JLON=KSTART,KPROF
      PDELP (JLON,JLEV)=PRES(JLON,JLEV)-PRES(JLON,JLEV-1)
      PRDELP(JLON,JLEV)=_ONE_/PDELP(JLON,JLEV)
      PRPP  (JLON,JLEV)=_ONE_/(PRES(JLON,JLEV)*PRES(JLON,JLEV-1))
      PLNPR (JLON,JLEV)=PDELP(JLON,JLEV)*SQRT(PRPP(JLON,JLEV))
      PALPH (JLON,JLEV)=_ONE_-PRES(JLON,JLEV-1)*PRDELP(JLON,JLEV)&
       &*PLNPR(JLON,JLEV)
      PRTGR (JLON,JLEV)=PRDELP(JLON,JLEV)&
       &*(PVDELB(JLEV)+PVC(JLEV)*PLNPR(JLON,JLEV)*PRDELP(JLON,&
       &JLEV))
      PRPRES(JLON,JLEV)=_ONE_/PRES(JLON,JLEV)
    ENDDO
  ENDDO

  DO JLEV=1,IFIRST-1
    DO JLON=KSTART,KPROF
      PDELP (JLON,JLEV)=PRES(JLON,JLEV)
      PRDELP(JLON,JLEV)=_ONE_/PDELP(JLON,JLEV)
      PLNPR (JLON,JLEV)=_TWO_+RCVD/RD
      PALPH (JLON,JLEV)=_ONE_
      PRTGR (JLON,JLEV)=PRDELP(JLON,JLEV)*PVDELB(JLEV)
      PRPRES(JLON,JLEV)=_ONE_/PRES(JLON,1)
      PRPP  (JLON,JLEV)=(PLNPR(JLON,JLEV)*PRDELP(JLON,JLEV))**2
    ENDDO
  ENDDO

ENDIF

! (PLNPR(JLON,1) AND PRPP(JLON,1) ARE A PRIORI NOT USED LATER)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE GPXYB
