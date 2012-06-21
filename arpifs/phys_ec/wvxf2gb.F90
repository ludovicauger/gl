SUBROUTINE WVXF2GB(NFIELDS, NWVFIELDS, NC, NR, ISEC1, ISEC2, FIELDS)


#include "tsmbkind.h"

USE PTRGP0   , ONLY : MWAVES0
USE YOMGPPB  , ONLY : GPPBUF
USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NPROMA
USE YOMDPHY  , ONLY : NGP
USE YOMCT0   , ONLY : NPROC    ,NSTEPINI ,&
                      &CTYPE    ,LOBSC1
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC3    ,NSEC4    ,&
            &RSEC3    ,NSEC2GG  ,RSEC2
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
USE YOMTAG   , ONLY : MTAGDISTGP !Associated with a commented statement!
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : TSTEP
USE YOMMPI   , ONLY : MREALT
USE MPL_MODULE

#ifdef DOC

!**** *WVXF2GB*  - Initialize the wave gridpoint fields from GRIB

!     Purpose.
!     --------
!           Initialize the gridpoint fields of the model from GRIB file.

!**   Interface.
!     ----------
!        *CALL* *WVXF2GB(NFIELDS, NWVFIELDS, NC, NR, ISEC1, ISEC2, FIELDS)*

!        Explicit arguments : 
!        ------------------
!            NFIELDS - Number of ATM fields to pass to WAVE
!            NWVFIELDS - Number of WAVE fields to pass to ATM
!            NC - Number of longitude lines
!            NR - Number of latitude lines
!            ISEC1 - GRIB ISEC1 ... Only time elements are used.
!            ISEC2 - GRIB ISEC2 ... ATM grid characteristics.
!            FIELDS - Array holding the ATM fields.
! 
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

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: NWVFIELDS
INTEGER_M, INTENT(IN) :: NFIELDS
INTEGER_M, INTENT(OUT) :: NC, NR
REAL_B, INTENT(OUT) :: FIELDS(NGPTOTG,NFIELDS)
INTEGER_M, INTENT(OUT) :: ISEC1(255), ISEC2(22+NDGLG)

REAL_B :: ZGP(NPROMA,NGP)
REAL_B :: ZFLOC(NGPTOT,NFIELDS)
INTEGER_M :: ISEC0(SIZE(NSEC0))
INTEGER_M :: ISEC3(SIZE(NSEC3)),ISEC4(SIZE(NSEC4))

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, IEND, &
             &IPCT, IST, &
             &ITAG, IFLD, IGRIBCD, JCONS, &
             &JGL, JROC, JSTGLO

!     LOCAL REAL SCALARS
REAL_B :: ZDUMMY(1)

INTERFACE
#include "sc2rdg.h"
#include "pregrbenc.h"
END INTERFACE

!cjfe
!cjfeFIELDS = 0.

! 1* Copy the grid definition from NSEC2GG, NDLON, and NDGLG and then
!    Prepare the time of the fields using NSEC1: 

NC = NDLON
NR = NDGLG

!*       WRITE SURFACE FIELDS
!  GIVE A DUMMY GRIB CODE (165 is used: U COMPONENT OF 10m WIND)

IGRIBCD=165
CALL PREGRBENC(IGRIBCD,0,'GG','SFC',&
 & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
 & ZDUMMY)
ISEC1(6)=165
! Set forecast range in minutes. Add the initial range nstepini (hours)
! of 4DVar trajectory run in case it starts from type=fc.
ISEC1(15)=0
JCONS=60
IF ((CTYPE == 'fc').AND.LOBSC1) THEN
  ISEC1(16)=NINT((REAL(NSTEP,JPRB)*TSTEP+NSTEPINI*3600)/REAL(JCONS,JPRB))
ELSE
  ISEC1(16)=NINT(REAL(NSTEP,JPRB)*TSTEP/REAL(JCONS,JPRB))
ENDIF
IF(ISEC1(16) >= (2**16-1)) THEN
  ISEC1(15)=1
  JCONS=3600
  ISEC1(16)=NINT(REAL(NSTEP,JPRB)*TSTEP/REAL(JCONS,JPRB))
ENDIF
ISEC1(18)=10


! 2* Read the work file from the grid-point-buffer:
! 2.1* READ WORK FILE

CALL GSTATS(1425,0)
!$OMP PARALLEL PRIVATE(JSTGLO,IST,IEND,IPCT,I,IFLD,JGL,ZGP)
!$OMP DO SCHEDULE(STATIC)
DO JSTGLO=1,NGPTOT,NPROMA
  IST    = 1
  IEND   = MIN(NPROMA,NGPTOT-JSTGLO+1)
  IPCT   = 1

  CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP)

! 2.2* COPY DATA INTO WORKFILE
  DO I=1, NFIELDS
    IFLD = MWAVES0+NWVFIELDS-1+I
    DO JGL =IST,IEND
      ZFLOC(JSTGLO+JGL-1,I) = ZGP(JGL,IFLD)
    ENDDO
  ENDDO
ENDDO
!$OMP END DO
!$OMP END PARALLEL
CALL GSTATS(1425,1)

! 3* Collect the fields from all PE's to all PEs:


CALL GATHERGPF(ZFLOC,FIELDS,NFIELDS,-1)


!     IF (NPROC.GT.1) THEN
!        IF(LOUTPUT) THEN
!          CLOSE(NULOUT)
!        ENDIF
!        CALL MPL_BARRIER(CDSTRING='WVXF2BG:')
!     ENDIF
!     CALL ABOR1(' IN WVRG2GB ')

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WVXF2GB
