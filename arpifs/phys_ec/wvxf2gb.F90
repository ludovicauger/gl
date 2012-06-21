SUBROUTINE WVXF2GB(K_NFIELDS, K_NWVFIELDS, K_NC, K_NR, P_FCRANGE,&
 & K_ISEC1, K_ISEC2, P_FIELDS)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE PTRGP0   , ONLY : MWAVES0
USE YOMGPPB  , ONLY : GPPBUF
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NPROMA
USE YOMDPHY  , ONLY : NGP
USE YOMCT0   , ONLY :     NSTEPINI ,&
 & CTYPE    ,LOBSC1  
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  
USE YOMGRB   , ONLY : NSEC0    ,NSEC3    ,NSEC4    
USE YOMTAG   , ONLY :  !Associated with a commented statement!
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP

#ifdef DOC

!**** *WVXF2GB*  - Initialize the wave gridpoint fields from GRIB

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from GRIB file.

!**   Interface.
!     ----------
!        *CALL* *WVXF2GB(NFIELDS, NWVFIELDS, NC, NR, P_FCRANGE,
!                        ISEC1, ISEC2, FIELDS)*
!        Explicit arguments : 
!        ------------------
!            NFIELDS - Number of ATM fields to pass to WAVE
!            NWVFIELDS - Number of WAVE fields to pass to ATM
!            NC - Number of longitude lines
!            NR - Number of latitude lines
!            P_FCRANGE - FORECAST RANGE IN SECONDS
!            ISEC1 - GRIB ISEC1 ... Only time elements are used.
!            ISEC2 - GRIB ISEC2 ... ATM grid characteristics.
!            FIELDS - Array holding the ATM fields.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        LARS ISAKSEN *ECMWF*
!        JIM DOYLE

!     Modifications:
!     --------------
!        J. Bidlot   : 97-06-13: make use of the wave part of the work array.
!        R. El Khatib: 99-12-28: remove poles rows.
!        D.Dent      : 00-09-01: convert from MPE to MPL.
!        S. Abdalla  : 01-11-27: Generalise the ATM-WAVE interface.
!        M.Hamrud    : 02-01-10 Replaced call to MODNSEC with call to
!                                new routine PREGRBENC
!        D.Salmond   : 02-08-14  MPL_BROADCAST inserted instead of 
!                                MPL_SEND / MPL_RECV
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: K_NFIELDS 
INTEGER(KIND=JPIM),INTENT(IN)    :: K_NWVFIELDS 
INTEGER(KIND=JPIM),INTENT(OUT)   :: K_NC 
INTEGER(KIND=JPIM),INTENT(OUT)   :: K_NR 
INTEGER(KIND=JPIM),INTENT(INOUT) :: K_ISEC1(255) 
INTEGER(KIND=JPIM),INTENT(INOUT) :: K_ISEC2(22+NDGLG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_FCRANGE
REAL(KIND=JPRB)   ,INTENT(OUT)   :: P_FIELDS(NGPTOTG,K_NFIELDS) 
REAL(KIND=JPRB) :: ZGP(NPROMA,NGP)
REAL(KIND=JPRB) :: ZFLOC(NGPTOT*K_NFIELDS)
INTEGER(KIND=JPIM) :: ISEC0(SIZE(NSEC0))
INTEGER(KIND=JPIM) :: ISEC3(SIZE(NSEC3)),ISEC4(SIZE(NSEC4))

INTEGER(KIND=JPIM) :: I, IEND, &
 & IPCT, IST, IFLD, IGRIBCD, JCONS, &
 & JGL, JSTGLO  

REAL(KIND=JPRB) :: ZDUMMY(1)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "gathergpf.intfb.h"
#include "pregrbenc.intfb.h"
#include "sc2rdg.intfb.h"

!cjfe
!cjfeFIELDS = 0.

! 1* Copy the grid definition from NSEC2GG, NDLON, and NDGLG and then
!    Prepare the time of the fields using NSEC1: 

IF (LHOOK) CALL DR_HOOK('WVXF2GB',0,ZHOOK_HANDLE)
K_NC = NDLON
K_NR = NDGLG

!*       WRITE SURFACE FIELDS
!  GIVE A DUMMY GRIB CODE (165 is used: U COMPONENT OF 10m WIND)

IGRIBCD=165
CALL PREGRBENC(IGRIBCD,0,'GG','SFC',&
 & ISEC0,K_ISEC1,K_ISEC2,ISEC3,ISEC4,&
 & ZDUMMY)  
K_ISEC1(6)=165
! Set forecast range in minutes. Add the initial range nstepini (hours)
! of 4DVar trajectory run in case it starts from type=fc.
! Note that K_ISEC1(15) is no longer use by WAM but rather P_FCRANGE
! which is set in seconds.
K_ISEC1(15)=0
JCONS=60
IF ((CTYPE == 'fc').AND.LOBSC1) THEN
  P_FCRANGE=REAL(NSTEP,JPRB)*TSTEP+NSTEPINI*3600
ELSE
  P_FCRANGE=REAL(NSTEP,JPRB)*TSTEP
ENDIF
K_ISEC1(16)=NINT(P_FCRANGE/REAL(JCONS,JPRB))
IF(K_ISEC1(16) >= (2**16-1)) THEN
  K_ISEC1(15)=1
  JCONS=3600
  K_ISEC1(16)=NINT(REAL(NSTEP,JPRB)*TSTEP/REAL(JCONS,JPRB))
ENDIF
K_ISEC1(18)=10

! 2* Read the work file from the grid-point-buffer:
! 2.1* READ WORK FILE

CALL GSTATS(1425,0)
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JSTGLO,IST,IEND,IPCT,I,IFLD,JGL,ZGP)
DO JSTGLO=1,NGPTOT,NPROMA
  IST    = 1
  IEND   = MIN(NPROMA,NGPTOT-JSTGLO+1)
  IPCT   = 1

  CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP)

! 2.2* COPY DATA INTO WORKFILE
  DO I=1, K_NFIELDS
    IFLD = MWAVES0+K_NWVFIELDS-1+I
    DO JGL =IST,IEND
      ZFLOC(JSTGLO+JGL-1+NGPTOT*(I-1)) = ZGP(JGL,IFLD)
    ENDDO
  ENDDO
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1425,1)

! 3* Collect the fields from all PE's to all PEs:

CALL GATHERGPF(ZFLOC,P_FIELDS,K_NFIELDS,-1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WVXF2GB',1,ZHOOK_HANDLE)
END SUBROUTINE WVXF2GB
