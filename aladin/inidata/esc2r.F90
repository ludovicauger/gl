SUBROUTINE ESC2R(KTIMLEV,LDGP,KFIELDS,PDATA,KDIM)


!**** *ESC2R* - Read in Large scale gridpoint/spectral data

!     Purpose : Read in Large scale gridpoint/spectral data
!     -------   Interpolate in time, and put in "local to a task"
!                array  PDATA.

!**   Interface :
!     ----------
!       *CALL* *ESC2R(....)

!     Explicit arguments :
!     -------------------
!           KTIMLEV: 0, 1 or 9 if called from time t0, t1 ot t9 resp.
!           PDATA  : input data to transfer
!           KDIM   : horizontal dimension of PDATA
!           KFIELDS: number of fields in PDATA
!           KGL    : first latitude in packet (for gridpoints)
!           LDGP   : .TRUE. for gridpoint computation ; else spectral computation

!     Implicit arguments :  A few ...
!     -------------------
!     Method.
!     ------
!     Externals. None
!     ---------
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq  *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-04-16
!          G. Radnoti: 94-01-14 including linear interpolation to time t1
!          V. Ivanovici: 94-06-23 corection of the wights for the backward
!                                 integration during DFI
!          Modified : 95-06-03  F90-LD
!          Modified : 96-06-11  L.D. ->AL06
!ms        Modified : 97-05-??  M.Siroka : incremental DFI for LELAM
!          Modified : 97-09-05  D.Dvorak -> quadratic interpolation of LBC
!          Modified : 98-11-19  C.Fischer: cleaning
!        R. El Khatib 99-04-07 : spectral aspect + cleanups
!             C. Soci 00-04-05 : boundary data perturbations added
!          Modified : 02-09-11 : C. Moussy(JMA): KTIMLEV=9 for tendency coupling 
!          Modified : 03-04-03 : P.Termonia: implement Radnoti's new coupling design
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2
USE YEMGT3B  , ONLY : NEDLST   ,GT3BUF   ,SP3UBC  ,GT3GRD
USE YEMDYN   , ONLY : NEFRCL
USE YEMCT0   , ONLY : LQCPL    ,LRDLSG    ,RLSDX
USE YEMCT3   , ONLY : EWB1     ,EWB2     ,LESWLS, NETLS1
USE YOMCT0   , ONLY : NCONF,   LTENC    ,LALLTC
USE YOMCT2   , ONLY : NSTAR2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP
USE YOMINI   , ONLY : LBIAS


IMPLICIT NONE


INTEGER_M, INTENT(IN)  :: KDIM, KFIELDS,  KTIMLEV
LOGICAL, INTENT(IN)  :: LDGP
REAL_B,    INTENT(OUT) :: PDATA(KDIM,KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I3SIZE, IGT3, ISTART,&
             &ISWAP1, ISWAP2, ISWAP3, ISWP0, ISWP1, ISWP2, &
             &JF, JSE

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSKIP

!     LOCAL REAL SCALARS
REAL_B :: ZINC, ZWB0, ZWB1, ZWB2, ZWB3


!     ISWP0 : start adress of 1st coupling data in GT3BUF/SP3UBC if quadratic coupling
!     ISWP1 : start adress of 1st or 2nd (if quadratic coupling) coupling data in
!             GT3BUF/SP3UBC
!     ISWP2 : start adress of last coupling data in GT3BUF/SP3UBC
!     I3SIZE: size of 1 coupling dataset in GT3BUF/SP3UBC

!----------------------------------------------------------------------


!     1.     PREPARATIONS
!            ------------
!  
IF (KTIMLEV == 9.AND.(.NOT.LDGP.OR..NOT.LTENC)) THEN
  CALL ABOR1('ESC2R : ABOR1 CALLED: KTIMLEV == 9.AND.(.NOT.LDGP.OR..NOT.LTENC)')
ENDIF
!
!     1.1 Size of a coupling dataset
!         --------------------------

IF (LDGP) THEN
  I3SIZE=NEDLST*KFIELDS
  ISTART=0
ELSE
  I3SIZE=1
  ISTART=1
ENDIF

!     1.2 Adresses of the coupling datasets
!         ---------------------------------

IF (LQCPL) THEN
  ISWP0=ISTART
  ISWP1=ISTART+I3SIZE
  ISWP2=ISTART+I3SIZE*2
ELSE
  IF (LESWLS) THEN
    ISWAP1=ISTART+I3SIZE
    ISWAP2=ISTART
  ELSE
    ISWAP1=ISTART
    ISWAP2=ISTART+I3SIZE
  ENDIF
    ISWAP3=ISTART+I3SIZE*2
ENDIF

!     1.3 Time management
!         ---------------

IF ( NCONF /= 701 ) THEN
  IF (LQCPL) THEN
    IF (KTIMLEV == 0)THEN
      ZWB2=EWB2
    ELSEIF(KTIMLEV == 1) THEN
      IF (TSTEP > _ZERO_) THEN
        ZWB2=EWB2+_ONE_
      ELSE
        ZWB2=EWB2-_ONE_
      ENDIF
    ELSEIF(KTIMLEV == 9) THEN
      IF (NSTEP == NETLS1) THEN
        CALL ABOR1('ESC2R : ABOR1 CALLED: NSTEP == NETLS1 and KTIMLEV == 9')
      ELSEIF (TSTEP > _ZERO_) THEN
        ZWB2=EWB2-_ONE_
      ELSE
        ZWB2=EWB2+_ONE_
      ENDIF 
    ELSE
      CALL ABOR1('ESC2R : INTERNAL ERROR KTIMLEV')
    ENDIF
    ZWB1=ZWB2**2
    ZWB0=_ONE_
  ELSE
    IF (KTIMLEV == 0) THEN
      ZWB1=EWB1
      ZWB2=EWB2
      ZWB3=_ZERO_
    ELSEIF(KTIMLEV == 1) THEN
      IF (TSTEP > _ZERO_) THEN
        ZINC=_ONE_/REAL(NEFRCL,JPRB)
      ELSE
        ZINC=-_ONE_/REAL(NEFRCL,JPRB)
      ENDIF
      IF (LBIAS) THEN
!ms           incremental DFI => extrapolation forward => ZINC vice versa
        ZINC=-_ONE_*ZINC
      ENDIF
      ZWB1=EWB1-ZINC
      ZWB2=EWB2+ZINC
      ZWB3=_ZERO_
    ELSEIF(KTIMLEV == 9) THEN
      IF (NSTEP == NSTAR2.OR.(NSTEP == NETLS1.AND..NOT.LALLTC)) THEN
          CALL ABOR1('ESC2R : ABOR1 CALLED: should not be called with KTIMLEV == 9')
      ELSEIF(TSTEP > _ZERO_) THEN
        IF (NSTEP == NETLS1) THEN
          ZWB3=_ONE_/REAL(NEFRCL,JPRB)
          ZWB1=_ONE_-ZWB3
          ZWB2=_ZERO_
        ELSE
          ZINC=-_ONE_/REAL(NEFRCL,JPRB)
          IF (LBIAS) THEN
            ZINC=-ZINC
          ENDIF
          ZWB1=EWB1-ZINC
          ZWB2=EWB2+ZINC
          ZWB3=_ZERO_
        ENDIF
      ELSE
        ZINC=_ONE_/REAL(NEFRCL,JPRB)
        IF (LBIAS) THEN
          ZINC=-ZINC
        ENDIF
        ZWB1=EWB1-ZINC
        ZWB2=EWB2+ZINC
        ZWB3=_ZERO_
      ENDIF 
    ELSE
      CALL ABOR1('ESC2R : INTERNAL ERROR KTIMLEV')
    ENDIF
  ENDIF
ENDIF


!     2.     COMPUTE LARGE SCALE DATA
!            ------------------------

IF (LDGP) THEN

!       2.1 Gridpoint data
!           --------------

  DO JF=1,NEDLST
    IF (NCONF == 701) THEN
      PDATA(JF,1:KFIELDS)=GT3BUF(ISWAP2+1+(JF-1)*KFIELDS:ISWAP2+JF*KFIELDS)
    ELSE
      IF (LQCPL) THEN
        PDATA(JF,1:KFIELDS)=ZWB0*GT3BUF(ISWP0+1+(JF-1)*KFIELDS:ISWP0+JF*KFIELDS)&
               &+ZWB1*GT3BUF(ISWP1+1+(JF-1)*KFIELDS:ISWP1+JF*KFIELDS)&
               &+ZWB2*GT3BUF(ISWP2+1+(JF-1)*KFIELDS:ISWP2+JF*KFIELDS)
      ELSE
	  IF(.NOT.LRDLSG) THEN
	    IF (LTENC.AND.LALLTC) THEN
            PDATA(JF,1:KFIELDS)=&
                 & ZWB1*GT3BUF(ISWAP1+1+(JF-1)*KFIELDS:ISWAP1+JF*KFIELDS)&
                 &+ZWB2*GT3BUF(ISWAP2+1+(JF-1)*KFIELDS:ISWAP2+JF*KFIELDS)&
                 &+ZWB3*GT3BUF(ISWAP3+1+(JF-1)*KFIELDS:ISWAP3+JF*KFIELDS)
          ELSE
            PDATA(JF,1:KFIELDS)=ZWB1*GT3BUF(ISWAP1+1+(JF-1)*KFIELDS:ISWAP1+JF*KFIELDS)&
                 &+ZWB2*GT3BUF(ISWAP2+1+(JF-1)*KFIELDS:ISWAP2+JF*KFIELDS)
          ENDIF
        ELSE
          PDATA(JF,1:KFIELDS)=ZWB1*(GT3BUF(ISWAP1+1+(JF-1)*KFIELDS:ISWAP1+JF*KFIELDS)-RLSDX*GT3GRD(ISWAP1+1+(JF-1)*KFIELDS:ISWAP1+JF*KFIELDS))&
		 &+ZWB2*(GT3BUF(ISWAP2+1+(JF-1)*KFIELDS:ISWAP2+JF*KFIELDS)-RLSDX*GT3GRD(ISWAP2+1+(JF-1)*KFIELDS:ISWAP2+JF*KFIELDS))
        ENDIF
      ENDIF
    ENDIF
  ENDDO

ELSE

!       2.2 Spectral data
!           -------------
  CALL ABOR1('LRUBC option is not maintained for coupling') 
!! PT commented out:
!  IF (NCONF == 701) THEN
!    DO JF=1,KFIELDS
!      DO JSE=1,NSPEC2
!        PDATA(JSE,JF)=GT3BUF(ISWAP2+IGT3)
!      ENDDO
!    ENDDO
!  ELSE
!    IF (LQCPL) THEN
!      DO JF=1,KFIELDS
!        DO JSE=1,NSPEC2
!          PDATA(JSE,JF)=ZWB0*SP3UBC(JSE,JF,ISWP0)&
!           &+ZWB1*SP3UBC(JSE,JF,ISWP1)&
!           &+ZWB2*SP3UBC(JSE,JF,ISWP2)
!        ENDDO
!      ENDDO
!    ELSE
!      DO JF=1,KFIELDS
!        DO JSE=1,NSPEC2
!          PDATA(JSE,JF)=ZWB1*SP3UBC(JSE,JF,ISWAP1)+ZWB2*SP3UBC(JSE,JF,ISWAP2)
!        ENDDO
!      ENDDO
!    ENDIF
!  ENDIF

ENDIF

RETURN
END SUBROUTINE ESC2R
