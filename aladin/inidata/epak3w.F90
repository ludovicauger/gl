SUBROUTINE EPAK3W (PDATA,KFIELDS,LDGP)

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
!        Modified 03-04-03 : P.Termonia -> Radnoti's new coupling design
!      --------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NSPEC2
USE YOMCT0   , ONLY : LTENC    ,LALLTC
USE YEMGT3B  , ONLY :NEDLST   ,GT3BUF   ,SP3UBC
USE YEMDYN   , ONLY : NEFRCL
USE YEMCT0   , ONLY : LQCPL    ,NDD01
USE YEMCT3   , ONLY : LESWLS


IMPLICIT NONE


INTEGER_M, INTENT(IN) :: KFIELDS
LOGICAL, INTENT(IN) :: LDGP
REAL_B,    INTENT(IN) :: PDATA(NEDLST*KFIELDS)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I3SIZE, ISTART, ISWAP,ISWAP1, ISWP1, ISWP2, ISWP3, &
             &JF, JSE

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLSKIP

!     LOCAL REAL SCALARS
REAL_B ::  ZFRCL, ZRVFRCL, ZRVSQFRCL, ZSQFRCL
REAL_B, ALLOCATABLE :: Z00(:)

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

  IF (LQCPL) THEN
    IF (NDD01 == 1) THEN
      GT3BUF(ISWP1+1:ISWP1+NEDLST*KFIELDS)=PDATA(1:NEDLST*KFIELDS)
    ELSEIF (NDD01 == 2) THEN
      GT3BUF(ISWP3+1:ISWP3+NEDLST*KFIELDS)=(PDATA(1:NEDLST*KFIELDS)-GT3BUF(ISWP1+1:ISWP1+NEDLST*KFIELDS))*ZRVFRCL
      GT3BUF(ISWP2+1:ISWP2+NEDLST*KFIELDS)=0
    ELSEIF (NDD01 == 0) THEN
      ALLOCATE(Z00(NEDLST*KFIELDS))
      Z00(1:NEDLST*KFIELDS) = GT3BUF(ISWP2+1:ISWP2+NEDLST*KFIELDS)*ZSQFRCL &
               &+ GT3BUF(ISWP3+1:ISWP3+NEDLST*KFIELDS)*ZFRCL &
               &+ GT3BUF(ISWP1+1:ISWP1+NEDLST*KFIELDS)
      GT3BUF(ISWP3+1:ISWP3+NEDLST*KFIELDS)=&
               &_HALF_*ZRVFRCL*(PDATA(1:NEDLST*KFIELDS)-GT3BUF(ISWP1+1:ISWP1+NEDLST*KFIELDS))
      GT3BUF(ISWP1+1:ISWP1+NEDLST*KFIELDS)=Z00(1:NEDLST*KFIELDS)
      GT3BUF(ISWP2+1:ISWP2+NEDLST*KFIELDS)=&
               &(PDATA(1:NEDLST*KFIELDS)-GT3BUF(ISWP1+1:ISWP1+NEDLST*KFIELDS)&
               &-GT3BUF(ISWP3+1:ISWP3+NEDLST*KFIELDS)*ZFRCL &
               &)*ZRVSQFRCL
      DEALLOCATE(Z00)
    ELSE
              CALL ABOR1('EPAK3W : INTERNAL ERROR NDD01')
    ENDIF
  ELSEIF (LTENC.AND.LALLTC) THEN
    GT3BUF(ISWAP1+1:ISWAP1+NEDLST*KFIELDS)=GT3BUF(ISWAP+1:ISWAP+NEDLST*KFIELDS)
    GT3BUF(ISWAP+1:ISWAP+NEDLST*KFIELDS)=PDATA(1:NEDLST*KFIELDS)
  ELSE
    GT3BUF(ISWAP+1:ISWAP+NEDLST*KFIELDS)=PDATA(1:NEDLST*KFIELDS)
  ENDIF


ELSE




!       2.2 Store spectral data
!           -------------------

!rg temporary
!  IF (LQCPL) THEN
!    IF (NDD01 == 1) THEN
!      DO JF=1,KFIELDS
!        DO JSE=1,NSPEC2
!          SP3UBC(JSE,JF,ISWP1)=PDATA(JSE,JF)
!        ENDDO
!      ENDDO
!    ELSEIF (NDD01 == 2) THEN
!      DO JF=1,KFIELDS
!        DO JSE=1,NSPEC2
!          SP3UBC(JSE,JF,ISWP3)=(PDATA(JSE,JF)-SP3UBC(JSE,JF,ISWP1))*ZRVFRCL
!          SP3UBC(JSE,JF,ISWP2)=0
!        ENDDO
!      ENDDO
!    ELSEIF (NDD01 == 0) THEN
!      DO JF=1,KFIELDS
!        DO JSE=1,NSPEC2
!          Z00 = SP3UBC(JSE,JF,ISWP2)*ZSQFRCL &
!           &+ SP3UBC(JSE,JF,ISWP3)*ZFRCL &
!           &+ SP3UBC(JSE,JF,ISWP1)
!          SP3UBC(JSE,JF,ISWP3)=_HALF_*ZRVFRCL &
!           &*(PDATA(JSE,JF)-SP3UBC(JSE,JF,ISWP1))
!          SP3UBC(JSE,JF,ISWP1)=Z00
!          SP3UBC(JSE,JF,ISWP2)=(PDATA(JSE,JF)-SP3UBC(JSE,JF,ISWP1)&
!           &-SP3UBC(JSE,JF,ISWP3)*ZFRCL &
!           &)*ZRVSQFRCL
!        ENDDO
!      ENDDO
!    ELSE
!      CALL ABOR1('EPAK3W : INTERNAL ERROR NDD01')
!    ENDIF
!  ELSE
!    DO JF=1,KFIELDS
!      DO JSE=1,NSPEC2
!        SP3UBC(JSE,JF,ISWAP)=PDATA(JSE,JF)
!      ENDDO
!    ENDDO
!  ENDIF
!rg

ENDIF

RETURN
END SUBROUTINE EPAK3W
