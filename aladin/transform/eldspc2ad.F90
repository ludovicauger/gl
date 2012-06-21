SUBROUTINE ELDSPC2AD(CDCONF,KFLEV,KM,KMLOC,PFFT,PVODI)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NLED2    ,NLED5    ,NFLSUR
USE YEMDIM   , ONLY : NDGLSUR
USE YEMSP    , ONLY : SPUB     ,SPVB

#ifdef DOC

!**** *ELDSPC2AD* Spectral computations in direct meridional FFT - adjoint

!     Purpose.
!     --------
!        To compute vorticity divergence from u and v after the direct
!        FFT transform.

!**   Interface.
!     ----------
!        CALL ELDSPC2AD(CDCONF,KFLEV,KM,KMLOC,PFFT,PVODI)

!        Explicit arguments :  CDCONF - configuration of work
!        --------------------  KFLEV  - number of levels
!                              KM     - global meridional wavenumber
!                              KMLOC  - local meridional wavenumber
!                              PFFT   - spectral fields for zonal
!                                      wavenumber KM (basic var.)
!                              PVODI  - spectral fields for zonal
!                                      wavenumber KM (vor. div.)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.  EUVVDAD - u and v to vorticity divergence
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT: from ELDSPC2 of ALADIN

!     Modifications.
!     --------------
!        Original : 96-08-12
!     R. El Khatib: 98-03-31 Calling sequence to EUVVDAD, remove CDCONF='P'
!     C. Fischer  : 99-04-22 Update for kmloc, itag to prepare M.P.
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KM
INTEGER_M :: KMLOC


CHARACTER*1 CDCONF
REAL_B :: PFFT(NDGLSUR,NLED2),PVODI(NDGLSUR,NLED5)
REAL_B :: ZUB(NFLSUR), ZVB(NFLSUR)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIV, IFLEV, ITAG, IV, J1, J2

!     ------------------------------------------------------------------

!*       1.    COMPUTE VORTICITY AND DIVERGENCE FROM U AND V.
!              ----------------------------------------------

!  return if nothing to do on this PE (message passing)

IF (KFLEV == 0) RETURN

IF (CDCONF == 'A' .OR. CDCONF == 'B' .OR. CDCONF == 'C'&
    &.OR. CDCONF == 'T') THEN
  IV=2*KFLEV+1
  IDIV=2*KFLEV+1
  ITAG=KFLEV
  IFLEV=KFLEV
  IF (KMLOC == 1) THEN
    ZUB(1:KFLEV)=SPUB(1:KFLEV)
    ZVB(1:KFLEV)=SPVB(1:KFLEV)
  ELSE
    ZUB(:)=_ZERO_
    ZVB(:)=_ZERO_
  ENDIF
  CALL EUVVDAD(ITAG,KM,KMLOC,IFLEV,PFFT(1,1),PFFT(1,IV)&
   &,PVODI(1,1),PVODI(1,IDIV),ZUB,ZVB,.TRUE.)
ELSEIF(CDCONF == 'G') THEN
  DO J2=1,NLED5
    DO J1=1,NDGLSUR
      PFFT(J1,J2) = PVODI(J1,J2)
    ENDDO
  ENDDO
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ELDSPC2AD
