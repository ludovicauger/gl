SUBROUTINE EPAK3W (PDATA,KDIM,KFIELDS,KGL,LDGP)

!**** EPAK3W
!     -------

!     Purpose
!     -------
!       Tranferrring one packet of the gridpoint state variables to GT3BUF
!       holding the E+I area only
!       or
!       Tranferrring spectral data variables to SP3UBC
!       for coupling on spectral data


!**   Interface.
!     ----------

!        Explicit arguments :
!        --------------------
!           PDATA  : input data to transfer
!           KDIM   : horizontal dimension of PDATA
!           KFIELDS: number of fields in PDATA
!           KGL    : first latitude in packet (for gridpoints)
!           LDGP   : .TRUE. for gridpoint computation ; else spectral computation

!        Implicit arguments :  Dimensions, scanning parameters
!        --------------------  description of E+I area

!     Method.
!     -------  Complete latitude by latitude transfer of points belonging to
!             the E+I zone only. Points in C zone are dropped.

!     Externals.
!     ----------
!               none

!     Reference.
!     ----------
!        Arpege/Aladin documentation and also documentation of Arepeg/IFS

!     Author.
!     -------
!        Alain Joly, CNRM/GMAP

!     Modifications.
!     --------------
!        2/10/92, original
!        Modified 96-05-22 : V.I. & L.D.  clean coupling
!        Modified 96-06-10 : L.D. -> AL06 rewrited
!        Modified 97-05-09 : D.Dvorak -> quadratic inerpolation of LBC
!        Modified 99-03-17 : C.Fischer - do some godam' cleaning
!        R. El Khatib 99-04-07 : spectral aspect + cleanups
!        Modified 02-09-06 : C. Moussy (JMA): tendency coupling
!      --------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2
USE YOMCT0   , ONLY : LTENC    ,LALLTC
USE YEMGT3B  , ONLY : NBZONLW  ,NBZONLE  ,NELOEN   ,NBZONC   ,&
            &NEDLST   ,GT3BUF   ,SP3UBC
USE YEMDYN   , ONLY : NEFRCL
USE YEMCT0   , ONLY : LQCPL    ,NDD01
USE YEMCT3   , ONLY : LESWLS


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KDIM, KFIELDS, KGL
LOGICAL, INTENT(IN) :: LDGP
REAL_B,    INTENT(IN) :: PDATA(KDIM,KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I3SIZE, ICOUNT, IGPOFF, IGT3, ILEN, ISTART,&
             &ISWAP,ISWAP1, ISWP1, ISWP2, ISWP3, IZGT, JAREA, &
             &JF, JGL, JLON, JSE

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSKIP

!     LOCAL REAL SCALARS
REAL_B :: Z00, ZFRCL, ZRVFRCL, ZRVSQFRCL, ZSQFRCL


!     IZGT  : index of gridpoint input data (for 1 field)
!     IGT3  : index of gridpoint coupling data (for ALL fields)
!     IGPOFF: offset due to gridpoint latitudes scanning
!     ISWP1 : start adress of 1st coupling data in GT3BUF/SP3UBC
!     ISWP2 : start adress of 2nd coupling data in GT3BUF/SP3UBC
!     ISWP3 : start adress of 3rd coupling data in GT3BUF/SP3UBC
!     I3SIZE: size of 1 coupling dataset in GT3BUF/SP3UBC
!     ISWAP: offset due to coupling data swap
!             (start adress to write data on GT3BUF/SP3UBC)

!--------------------------------------------------------------------------------


!     1.     PREPARATIONS
!            ------------

!     1.1 Size of a coupling dataset
!         --------------------------

IF (LDGP) THEN
  I3SIZE=NEDLST*KFIELDS
  ISTART=0
ELSE
  I3SIZE=1
  ISTART=1
ENDIF

!     1.2 Adresses of the coupling datasets + intermediate variables
!         ----------------------------------------------------------

IF (LQCPL) THEN
  ISWP1=ISTART
  ISWP2=ISTART+I3SIZE
  ISWP3=ISTART+I3SIZE*2
  ZFRCL=REAL(NEFRCL,JPRB)
  ZRVFRCL=_ONE_/ZFRCL
  ZSQFRCL=ZFRCL**2
  ZRVSQFRCL=_ONE_/ZSQFRCL
ELSE
  IF (LESWLS) THEN
    ISWAP=ISTART
  ELSE
    ISWAP=ISTART+I3SIZE
  ENDIF
  ISWAP1=ISTART+I3SIZE*2 
ENDIF


!     2.     STORE COUPLING DATA
!            -------------------

IF (LDGP) THEN

!       2.1 Store gridpoint data
!           --------------------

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

!       2.1.2 Fill buffer
!             -----------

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
          IF (LQCPL) THEN
            IF (NDD01 == 1) THEN
              GT3BUF(IGT3+ISWP1)=PDATA(IZGT,JF)
            ELSEIF (NDD01 == 2) THEN
              GT3BUF(IGT3+ISWP3)=(PDATA(IZGT,JF)-GT3BUF(IGT3+ISWP1))*ZRVFRCL
              GT3BUF(IGT3+ISWP2)=0
            ELSEIF (NDD01 == 0) THEN
              Z00 = GT3BUF(IGT3+ISWP2)*ZSQFRCL &
               &+ GT3BUF(IGT3+ISWP3)*ZFRCL &
               &+ GT3BUF(IGT3+ISWP1)
              GT3BUF(IGT3+ISWP3)=&
               &_HALF_*ZRVFRCL*(PDATA(IZGT,JF)-GT3BUF(IGT3+ISWP1))
              GT3BUF(IGT3+ISWP1)=Z00
              GT3BUF(IGT3+ISWP2)=&
               &(PDATA(IZGT,JF)-GT3BUF(IGT3+ISWP1)&
               &-GT3BUF(IGT3+ISWP3)*ZFRCL &
               &)*ZRVSQFRCL
            ELSE
              CALL ABOR1('EPAK3W : INTERNAL ERROR NDD01')
            ENDIF
          ELSEIF (LTENC.AND.LALLTC) THEN
            GT3BUF(IGT3+ISWAP1)=GT3BUF(IGT3+ISWAP)
            GT3BUF(IGT3+ISWAP)=PDATA(IZGT,JF)
          ELSE
            GT3BUF(IGT3+ISWAP)=PDATA(IZGT,JF)
          ENDIF
        ENDDO
      ELSE
        IZGT = IZGT + ILEN
      ENDIF
    ENDDO
  ENDDO

ELSE

!       2.2 Store spectral data
!           -------------------

  DO JF=1,KFIELDS
    DO JSE=1,NSPEC2
      IF (LQCPL) THEN
        IF (NDD01 == 1) THEN
          SP3UBC(JSE,JF,ISWP1)=PDATA(JSE,JF)
        ELSEIF (NDD01 == 2) THEN
          SP3UBC(JSE,JF,ISWP3)=(PDATA(JSE,JF)-SP3UBC(JSE,JF,ISWP1))*ZRVFRCL
          SP3UBC(JSE,JF,ISWP2)=0
        ELSEIF (NDD01 == 0) THEN
          Z00 = SP3UBC(JSE,JF,ISWP2)*ZSQFRCL &
           &+ SP3UBC(JSE,JF,ISWP3)*ZFRCL &
           &+ SP3UBC(JSE,JF,ISWP1)
          SP3UBC(JSE,JF,ISWP3)=_HALF_*ZRVFRCL &
           &*(PDATA(JSE,JF)-SP3UBC(JSE,JF,ISWP1))
          SP3UBC(JSE,JF,ISWP1)=Z00
          SP3UBC(JSE,JF,ISWP2)=(PDATA(JSE,JF)-SP3UBC(JSE,JF,ISWP1)&
           &-SP3UBC(JSE,JF,ISWP3)*ZFRCL &
           &)*ZRVSQFRCL
        ELSE
          CALL ABOR1('EPAK3W : INTERNAL ERROR NDD01')
        ENDIF
      ELSE
        SP3UBC(JSE,JF,ISWAP)=PDATA(JSE,JF)
      ENDIF
    ENDDO
  ENDDO

ENDIF

RETURN
END SUBROUTINE EPAK3W
