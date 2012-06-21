SUBROUTINE ESC2RAD(KTIMLEV,LDGP,KGL,KFIELDS,PDATA,KDIM)


!**** *ESC2RAD* - Write in Large scale gridpoint/spectral array

!     Purpose : Write in Large scale gridpoint/spectral array
!     -------   Project linearly in time the sensitivity to the Large Scale
!                forcing that is stored in the "local to a task"
!                array  PDATA.

!               Funny enough, this "time"-projection of the instantaneous
!               gradient with respect to the lateral boundaries is not
!               recommended in the Gustafsson paper (without much details).
!               It is however proposed as a convenient bypass for the adjoint
!               LBC formulation.
!               This routine therefore provides new values for the LBC
!               gradients on the Intermediate and Extension zones at
!               every timestep, BUT these gradients are defined for the
!               two coupling times in the model. Thus, the routine provides
!               gradients for 24, 18, 12, 6, 0 if the adjoint is run over
!               a 24 hour trajectory with a 6 hourly coupling.

!** Interface :
!   ----------
!     *CALL* *ESC2RAD(....)
!   Explicit arguments :
!   -------------------
!           KTIMLEV: 0 or 1 if called from time t0 or t1 resp.
!           LDGP   : .TRUE. for gridpoint computation ; else spectral computation
!           KGL    : first y of packet            (input)
!           KFIELDS: number of horizontal fields in PDATA (input)
!           PDATA  : "local to a task" array (output)
!           KDIM   : horizontal dimension of PDATA

!              Implicit arguments :  A few ...
!              -------------------
!     Method.
!     ------
!     Externals. None
!     ---------
!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998
!     Author.
!     ------
!        C. Fischer  *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 98-11-19
!                   after the cleaned esc2r from cycle AL09
!        Claude Fischer 99-08-02 : phase to cy11t2 on ryad's modif in esc2r
!----------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDGSAL   ,NSPEC2
USE YEMCT3   , ONLY : EWB1     ,EWB2     ,LESWLS
USE YOMCT0   , ONLY : NCONF
USE YEMGT3B  , ONLY : NBZONLW  ,NBZONLE  ,NELOEN   ,NBZONC   ,&
            &NEDLST   ,GT3BUF   ,SP3UBC
USE YEMDYN   , ONLY : NEFRCL
USE YOMDYN   , ONLY : TSTEP
USE YOMINI   , ONLY : LBIAS
USE YEMCT0   , ONLY : LQCPL    ,LEIOLS


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN)  :: KDIM, KFIELDS, KGL, KTIMLEV

!     DUMMY LOGICAL SCALARS
LOGICAL, INTENT(IN)  :: LDGP


!     DUMMY REAL ARRAYS
REAL_B,    INTENT(IN) :: PDATA(KDIM,KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I3SIZE, ICOUNT, IGPOFF, IGT3, ILEN, ISTART,&
             &ISWAP1, ISWAP2, ISWP0, ISWP1, ISWP2, IZGT, &
             &JAREA, JF, JGL, JLON, JSE

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSKIP

!     LOCAL REAL SCALARS
REAL_B :: ZINC, ZWB0, ZWB1, ZWB2

!     IZGT  : index of gridpoint output data (for 1 field)
!     IGT3  : index of gridpoint coupling data (for ALL fields)
!     IGPOFF: offset due to gridpoint latitudes scanning
!     ISWP0 : start adress of 1st coupling data in GT3BUF/SP3UBC if quadratic coupling
!     ISWP1 : start adress of 1st or 2nd (if quadratic coupling) coupling data in
!             GT3BUF/SP3UBC
!     ISWP2 : start adress of last coupling data in GT3BUF/SP3UBC
!     I3SIZE: size of 1 coupling dataset in GT3BUF/SP3UBC

!----------------------------------------------------------------------

!     1.     PREPARATIONS
!            ------------

!     1.1 IO scheme
!         ---------

IF (LEIOLS) THEN
  WRITE(NULOUT,*) 'LEIOLS=.TRUE. : NOT IMPLEMENTED'
  CALL ABOR1('ESC2RAD : ABOR1 CALLED')
ENDIF

!     1.2 Size of a coupling dataset
!         --------------------------

IF (LDGP) THEN
  I3SIZE=NEDLST*KFIELDS
  ISTART=0
ELSE
  I3SIZE=1
  ISTART=1
ENDIF

!     1.3 Adresses of the coupling datasets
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
ENDIF

!     1.4 Time management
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
    ELSE
      CALL ABOR1('ESC2RAD : INTERNAL ERROR KTIMLEV')
    ENDIF
    ZWB1=ZWB2**2
    ZWB0=_ONE_
  ELSE
    IF (KTIMLEV == 0) THEN
      ZWB1=EWB1
      ZWB2=EWB2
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
    ELSE
      CALL ABOR1('ESC2RAD : INTERNAL ERROR KTIMLEV')
    ENDIF
  ENDIF
ENDIF

!----------------------------------------------------------------------

!     2.     COMPUTE LARGE SCALE DATA
!            ------------------------

IF (LDGP) THEN

!       2.1 Gridpoint data
!           --------------

!       2.1.1 Gridpoint latitudes offset
!             --------------------------

  ICOUNT=0
  DO JGL=1,KGL-1
    DO JLON=1,NBZONLW(JGL)
      ICOUNT=ICOUNT+1
    ENDDO
    DO JLON=1,NBZONLE(JGL)
      ICOUNT=ICOUNT+1
    ENDDO
    DO JLON=1,NELOEN(JGL)
      ICOUNT=ICOUNT+1
    ENDDO
  ENDDO
  IGPOFF=ICOUNT*KFIELDS

!       2.1.2 Compute
!             -------

  IGT3=IGPOFF
  DO JF=1,KFIELDS
    IZGT=0
    DO JAREA=1,4
      IF (JAREA == 1) THEN
!             West coupled area
        ILEN=NBZONLW(KGL)
        LLSKIP=.FALSE.
      ELSEIF(JAREA == 2) THEN
!             Central uncoupled area
        ILEN=NBZONC(KGL)
        LLSKIP=.TRUE.
      ELSEIF(JAREA == 3) THEN
!             East coupled area
        ILEN=NBZONLE(KGL)
        LLSKIP=.FALSE.
      ELSEIF(JAREA == 4) THEN
!             Extension zone
        ILEN=NELOEN(KGL)
        LLSKIP=.FALSE.
      ELSE
        CALL ABOR1('EPAK3W : INTERNAL ERROR JAREA')
      ENDIF
      IF (.NOT.LLSKIP) THEN
        DO JLON=1,ILEN
          IZGT=IZGT + 1
          IGT3=IGT3 + 1
          IF (NCONF == 701) THEN
            GT3BUF(ISWAP2+IGT3)=PDATA(IZGT,JF)
          ELSE
            IF (LQCPL) THEN
              GT3BUF(ISWP0+IGT3)=ZWB0*PDATA(IZGT,JF)
              GT3BUF(ISWP1+IGT3)=ZWB1*PDATA(IZGT,JF)
              GT3BUF(ISWP2+IGT3)=ZWB2*PDATA(IZGT,JF)
            ELSE
              GT3BUF(ISWAP1+IGT3)=ZWB1*PDATA(IZGT,JF)
              GT3BUF(ISWAP2+IGT3)=ZWB2*PDATA(IZGT,JF)
            ENDIF
          ENDIF
        ENDDO
      ELSE
        IZGT = IZGT + ILEN
      ENDIF
    ENDDO
  ENDDO

ELSE

!       2.2 Spectral data
!           -------------

  DO JF=1,KFIELDS
    DO JSE=1,NSPEC2
      IF (NCONF == 701) THEN
        GT3BUF(ISWAP2+IGT3)=PDATA(JSE,JF)
      ELSE
        IF (LQCPL) THEN
          SP3UBC(JSE,JF,ISWP0)=ZWB0*PDATA(JSE,JF)
          SP3UBC(JSE,JF,ISWP1)=ZWB1*PDATA(JSE,JF)
          SP3UBC(JSE,JF,ISWP2)=ZWB2*PDATA(JSE,JF)
        ELSE
          SP3UBC(JSE,JF,ISWAP1)=ZWB1*PDATA(JSE,JF)
          SP3UBC(JSE,JF,ISWAP2)=ZWB2*PDATA(JSE,JF)
        ENDIF
      ENDIF
    ENDDO
  ENDDO

ENDIF

RETURN
END SUBROUTINE ESC2RAD
