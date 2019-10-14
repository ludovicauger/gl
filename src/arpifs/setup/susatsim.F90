SUBROUTINE SUSATSIM(KSAT,KMSAT)

!**** *SUSATSIM*  - SETUP RTTOV FOR SIMULATED SATELLITE IN POSPROCESSING

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        *CALL* *SUSATSIM*

!        EXPLICIT ARGUMENTS
!        --------------------
!          KSAT : number of fields
!          KMSAT: fields codes

!        IMPLICIT ARGUMENTS
!        --------------------
!        NONE

!     METHOD.
!     -------
!        So far this is hard coded for Meteosat 10.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      TOMAS WILHELMSSON *ECMWF*  2015-08-26

!     MODIFICATIONS.
!     --------------
!      R. El Khatib 27-Oct-2017 arguments KSAT and KMSAT
!     ------------------------------------------------------------------

USE PARKIND1,     ONLY : JPIM, JPRB
USE YOMHOOK,      ONLY : LHOOK, DR_HOOK
USE YOMLUN,       ONLY : NULERR, NULOUT
USE YOMMP0,       ONLY : NPROC, MYPROC
USE SATS_MIX,     ONLY : NLSAT
USE YOMSATSIM,    ONLY : NTOPLEVELS, NINST, NCHAN, &
 & MSATID, MSERIES, MINST, MCHAN, MRTCHAN, RCWN
USE ECSORT_MIX,   ONLY : KEYSORT
USE IOSTREAM_MIX, ONLY : INI_IOSTREAM
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM), INTENT(IN) :: KSAT
INTEGER(KIND=JPIM), INTENT(IN) :: KMSAT(KSAT)

INTEGER(KIND=JPIM), PARAMETER :: NRTLEV=44, JPMAXCHAN=20

INTEGER(KIND=JPIM), DIMENSION(KSAT) :: IERR, ISATID, IRTIDX, ISENSOR, INCHAN
INTEGER(KIND=JPIM), DIMENSION(KSAT) :: ISERIESID, ISATNO, ISATCOEF
INTEGER(KIND=JPIM), DIMENSION(KSAT) :: IRTOFFSET
LOGICAL,            DIMENSION(KSAT) :: LAEROSOL, LCLOUD

INTEGER(KIND=JPIM) :: IMSAT(KSAT)
INTEGER(KIND=JPIM) :: IVALCHANS(JPMAXCHAN,KSAT)
REAL(KIND=JPRB)    :: ZCWNCHANS(JPMAXCHAN,KSAT)

INTEGER(KIND=JPIM) :: J, ID, ICHAN, IDX, IINST, IRET, ILAST

REAL(KIND=JPRB) :: ZWL
REAL(KIND=JPRB) :: ZLEVS(NRTLEV)

LOGICAL :: LTELSEM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTEGER(KIND=JPIM) :: ISRCHEQ
EXTERNAL ISRCHEQ


!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "getsatid.intfb.h"

#include "rttvi.h"

IF (LHOOK) CALL DR_HOOK('SUSATSIM',0,ZHOOK_HANDLE)

!----------------------------------------------------------------------
!                  1. Allocations
!----------------------------------------------------------------------

ALLOCATE(NTOPLEVELS(KSAT))
ALLOCATE(NCHAN(KSAT))
ALLOCATE(MSATID(KSAT))
ALLOCATE(MSERIES(KSAT))
ALLOCATE(MINST(KSAT))
ALLOCATE(MCHAN(KSAT))
ALLOCATE(MRTCHAN(KSAT))
ALLOCATE(RCWN(KSAT))

!----------------------------------------------------------------------
!                  2. Decode KMSAT
!----------------------------------------------------------------------

! Format of KMSAT: SSSCCC, with 
! SSS=satellite/buffer id, and CCC=channel number 

! Save intent(in) to kmsat :
IMSAT(1:KSAT)=KMSAT(1:KSAT)
CALL KEYSORT(IRET,IMSAT,KSAT)

IINST = 0
ILAST = -9999
NCHAN(:) = 0
DO J = 1, KSAT
  ID =  IMSAT(J)/1000000
  MSATID(J) = ID
  MINST(J)  = (IMSAT(J) - 1000000*ID)/1000
  MCHAN(J)  = MOD(IMSAT(J),1000)
  IF (ILAST /= MSATID(J)) THEN
    IINST = IINST + 1
    ISATID(IINST) = ID
    ILAST = ID
  ENDIF
  IRTIDX(J) = IINST
  NCHAN(IINST) = NCHAN(IINST) + 1
ENDDO
NINST = IINST

!----------------------------------------------------------------------
!                  3. RTTOV initialisations
!----------------------------------------------------------------------

! Map from WMO satellite id to RTTOV series and satellite number
CALL GETSATID(NINST,ISATID,ISERIESID,ISATNO)

! Map from WMO satellite id to WMO series, WMO instrument and RTTOV sensor ids
DO J = 1, KSAT
  IDX = IRTIDX(J)
  SELECT CASE(MSATID(J))
  CASE(54)              ! METEOSAT-7  
    MSERIES(J)  = 332   !   MTP
    IINST       = 205   !   MVIRI
    IRTOFFSET(IDX) = 0 
    ISENSOR(IDX)   = 20
  CASE(55:56)           ! METEOSAT-8 to 9
    MSERIES(J) = 333    !   MSG 
    IINST      = 207    !   SEVIRI
    IRTOFFSET(IDX) = 3  !   Correction for erroneous numbering in RTTOV coef file
    ISENSOR(IDX)   = 21
  CASE(57)              ! METEOSAT-10  
    MSERIES(J) = 333    !   MSG 
    IINST      = 207    !   SEVIRI
    IRTOFFSET(IDX) = 0 
    ISENSOR(IDX)   = 21
  CASE(252:259)         ! GOES 8 to 15
    MSERIES(J) = 241    !   GOES 
    IINST      = 615    !   IMAGER
    IRTOFFSET(IDX) = 1  !   Correction for erroneous numbering in RTTOV coef file
    ISENSOR(IDX)   = 22
  CASE(171)             ! MTSAT-1R
    MSERIES(J) = 272    !   MTSAT 
    IINST      = 294    !   JAMI
    IRTOFFSET(IDX) = 1  !   *** RTTOV numbering is not contigous! ***
    ISENSOR(IDX)   = 24
  CASE(172)             ! MTSAT-2
    MSERIES(J) = 272    !   MTSAT 
    IINST      = 295    !   IMAGER/MTSAT-2
    IRTOFFSET(IDX) = 1  !   *** RTTOV numbering is not contigous! ***
    ISENSOR(IDX)   = 24
  CASE(173:174)         ! Himawari-8 to 9
    MSERIES(J) = 273    !   Himawari 
    IINST      = 297    !   AHI
    IRTOFFSET(IDX) = 0 
    ISENSOR(IDX)   = 56
  CASE DEFAULT
    WRITE(NULERR,*) 'Unknown satellite id:',MSATID(J)
    CALL ABOR1('SUSATSIM: IMSAT PROBLEM')
  END SELECT
  IF (IINST /= MINST(J)) THEN
    WRITE(NULERR,*) 'Wrong instrument ',MINST(J),' for satellite ',MSATID(J), &
     & ' should be ', IINST
    CALL ABOR1('SUSATSIM: IMSAT PROBLEM')
  ENDIF
ENDDO

ISATCOEF(1:NINST) = (/ (J,J=1,NINST) /)
LAEROSOL(1:NINST) = .FALSE.
LCLOUD  (1:NINST) = .TRUE.
INCHAN  (1:NINST) = 0

LTELSEM          = .FALSE.

CALL RTTVI(NPROC, MYPROC, IERR, &
 & NINST, NLSAT, JPMAXCHAN, &
 & ISATCOEF, ISERIESID, ISATNO, ISENSOR, &
 & INCHAN, IVALCHANS, ZCWNCHANS, &
 & NTOPLEVELS, &
 & ZLEVS, LAEROSOL, LCLOUD, LTELSEM)

IF (ANY(IERR(1:NINST) /= 0)) THEN
  DO J=1,NINST
    IF (IERR(J) /= 0) THEN
      WRITE(NULERR,*) ' RTTVI error for satid sensor:',ISATID(J), ISENSOR(J)
      WRITE(NULERR,*) ' RTTVI IERR=',IERR(J)
    ENDIF
  ENDDO
  CALL ABOR1('SUSATSIM: RTTVI PROBLEM')
ENDIF

WRITE(NULOUT,*) ' SUSATSIM: Simulated satellite images'
WRITE(NULOUT,*)
WRITE(NULOUT,*) 'Image Satellite Instrument Channel RTTOV channel Central wavelength (micron)'  

DO J = 1, KSAT
 IDX = IRTIDX(J)
 ICHAN = ISRCHEQ(JPMAXCHAN,IVALCHANS(1,IDX),1,MCHAN(J)-IRTOFFSET(IDX))
 IF (ICHAN > JPMAXCHAN) THEN
    WRITE(NULERR,*) 'Unknown channel number ',MCHAN(J), ' for satellite ',MSATID(J)
    CALL ABOR1('SUSATSIM: IMSAT PROBLEM')
 ENDIF
 MRTCHAN(J) = ICHAN
 RCWN(J)    = ZCWNCHANS(ICHAN,IDX)
 ZWL        = 1.0E4_JPRB/RCWN(J)
 WRITE(NULOUT,'(I4,I10,I11,I8,I14,F20.2)') J,MSATID(J),MINST(J),MCHAN(J),MRTCHAN(J),ZWL
ENDDO

WRITE(NULOUT,*)

CALL INI_IOSTREAM(KSATID=MSATID,KSERIES=MSERIES,KINST=MINST,KCHAN=MCHAN,PCWN=RCWN)

IF (LHOOK) CALL DR_HOOK('SUSATSIM',1,ZHOOK_HANDLE)
END SUBROUTINE SUSATSIM
