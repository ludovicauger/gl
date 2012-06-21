SUBROUTINE WVXF2GB(KUG,KVG,KLENG)


#include "tsmbkind.h"

USE PTRGP0   , ONLY : MWAVES0
USE YOMGPPB  , ONLY : GPPBUF
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDLON    ,NPROMA
USE YOMDPHY  , ONLY : NGP
USE YOMCT0   , ONLY : NPROC    ,NSTEPINI ,&
                      &CTYPE    ,LOBSC1
USE YOMLUN   , ONLY : NULOUT
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC3    ,NSEC4    ,&
            &RSEC3    ,NSEC2GG  ,RSEC2
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC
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
!        *CALL* *SUGRIDG(....*

!        Explicit arguments : 
!        ------------------
!               KFILE   - indicator for which file is to be read
!                         KFILE = 0 the CFNISH file is read
!                         KFILE = 1 the CFNGSH file is read
!                         KFILE = 2 the CFNRF  file is read
!                         KFILE = 5 the CFNPL file is read
!               KGP     - dimension for PFIELD
!               LDINOR  - switch for initializing the orography
!               LDSPOR  - switch indicating whether spectral orography
!                         field has been read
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
!        Modified 97-06-13 by J. Bidlot : make use of the wave specific
!                                         part of the work array.
!        R. El Khatib : 99-12-28 remove poles rows
!        D.Dent       : 00-09-01 convert from MPE to MPL
!        M.Hamrud     : 02-01-10 Replaced call to MODNSEC with call to
!                                new routine PREGRBENC

!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KLENG




REAL_B :: ZBUFU(NGPTOTG)
REAL_B :: ZBUFV(NGPTOTG)
REAL_B :: ZFLOCU(NGPTOTMX)
REAL_B :: ZFLOCV(NGPTOTMX)
REAL_B :: ZHELP1(NGPTOTMX), ZHELP2(NGPTOTMX)
REAL_B :: ZGP(NPROMA,NGP)
INTEGER_M :: KUG(NDLON*NDGL),KVG(NDLON*NDGL)
INTEGER_M :: ISEC0(SIZE(NSEC0)),ISEC1(SIZE(NSEC1)),ISEC2(SIZE(NSEC2GG))
INTEGER_M :: ISEC3(SIZE(NSEC3)),ISEC4(SIZE(NSEC4))

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, IEND, IENDROW, IERR, IGRIBCD, &
             &IPCT, IROF, IROFGR, IST, ISTROW, &
             &ITAG, IUFLD, IVFLD, IWORD, JCONS, &
             &JGL, JJ, JJPCT, JLON, JROC, JSTGLO

!     LOCAL REAL SCALARS
REAL_B :: ZMAXU, ZMAXV, ZMEANU, ZMEANV, ZMINU, ZMINV
REAL_B :: ZDUMMY(1)


INTERFACE
#include "sc2rdg.h"
#include "pregrbenc.h"
END INTERFACE


KLENG = NGPTOTG

IUFLD = MWAVES0+1

IVFLD = MWAVES0+2

!*       READ WORK FILE
DO JSTGLO=1,NGPTOT,NPROMA
  IST    = 1
  IEND   = MIN(NPROMA,NGPTOT-JSTGLO+1)
  IPCT   = 1

  CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGP)

!*       COPY DATA INTO WORKFILE
  DO JGL =IST,IEND
    ZFLOCU(JSTGLO+JGL-1) = ZGP(JGL,IUFLD)
    ZFLOCV(JSTGLO+JGL-1) = ZGP(JGL,IVFLD)
  ENDDO

ENDDO

!       WRITE(0,*) ' WVXF2GB  : Before OSNDGPF. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before OSNDGPF. myproc = ',myproc
CALL OSNDGPF(ZFLOCU,1)
CALL OSNDGPF(ZFLOCV,1)
!       WRITE(0,*) ' WVXF2GB  : Before ORCVGPF. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before ORCVGPF. myproc = ',myproc
IF(MYPROC == 1) THEN
  IF(NPROC == 1) THEN
    ZBUFU(1:NGPTOT)=ZFLOCU(1:NGPTOT)
    ZBUFV(1:NGPTOT)=ZFLOCV(1:NGPTOT)
  ELSE
    CALL ORCVGPF(ZBUFU,ZHELP1)
    CALL ORCVGPF(ZBUFV,ZHELP2)
  ENDIF
ENDIF

!       WRITE(0,*) ' WVXF2GB  : Before 1st BARRIER. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 1st BARRIER. myproc = ',
!    &        myproc
IF(NPROC > 1) THEN
  CALL MPL_BARRIER(CDSTRING='WVXF2BG:')
ENDIF

ITAG=9998
!       WRITE(0,*) ' WVXF2GB  : Before 1st send/recv. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 1st send/recv. myproc = ',
!    &        myproc
IF(MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPL_SEND(ZBUFU(1:NGPTOTG),KDEST=NPRCIDS(JROC),KTAG=ITAG, &
             &   CDSTRING='WVXF2GB:')
  ENDDO
ELSE
  CALL MPL_RECV(ZBUFU(1:NGPTOTG),KSOURCE=NPRCIDS(1),KTAG=ITAG, &
   & CDSTRING='WVXF2GB:')
ENDIF

!       WRITE(0,*) ' WVXF2GB  : Before 2nd BARRIER. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 2nd BARRIER. myproc = ',
!    &     myproc
IF(NPROC > 1) THEN
  CALL MPL_BARRIER(CDSTRING='WVXF2BG:')
ENDIF
!       WRITE(0,*) ' WVXF2GB  : Before 2nd send/recv. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 2nd send/recv. myproc = ',
!    &     myproc
ITAG=9999
IF(MYPROC == 1) THEN
  DO JROC=2,NPROC
    CALL MPL_SEND(ZBUFV(1:NGPTOTG),KDEST=NPRCIDS(JROC),KTAG=ITAG, &
             &   CDSTRING='WVXF2GB:')
  ENDDO
ELSE
  CALL MPL_RECV(ZBUFV(1:NGPTOTG),KSOURCE=NPRCIDS(1),KTAG=ITAG, &
   & CDSTRING='WVXF2GB:')
ENDIF

!       WRITE(0,*) ' WVXF2GB  : Before 3rd BARRIER. myproc = ',myproc
!       WRITE(nulout,*) ' WVXF2GB  : Before 3rd BARRIER. myproc = ',
!    &     myproc
IF(NPROC > 1) THEN
  CALL MPL_BARRIER(CDSTRING='WVXF2BG:')
ENDIF

ZMINU=ZBUFU(1)
ZMINV=ZBUFV(1)
ZMAXU=ZBUFU(1)
ZMAXV=ZBUFV(1)
ZMEANU=ZBUFU(1)
ZMEANV=ZBUFV(1)
DO JJ=2,KLENG
  ZMINU=MIN(ZMINU,ZBUFU(JJ))
  ZMINV=MIN(ZMINV,ZBUFV(JJ))
  ZMAXU=MAX(ZMAXU,ZBUFU(JJ))
  ZMAXV=MAX(ZMAXV,ZBUFV(JJ))
  ZMEANU=ZMEANU+ZBUFU(JJ)
  ZMEANV=ZMEANV+ZBUFV(JJ)
ENDDO
ZMEANU=ZMEANU/KLENG
ZMEANV=ZMEANV/KLENG
!       WRITE(0,*) ' WVXF2GB  : ZMINU,ZMAXU,ZMEANU ',
!    &    ZMINU,ZMAXU,ZMEANU,' myproc=',myproc
!       WRITE(0,*) ' WVXF2GB  : ZMINV,ZMAXV,ZMEANV ',
!    &    ZMINV,ZMAXV,ZMEANV,' myproc=',myproc
!       WRITE(NULOUT,*) ' WVXF2GB  : ZMINU,ZMAXU,ZMEANU ',
!    &    ZMINU,ZMAXU,ZMEANU
!       WRITE(NULOUT,*) ' WVXF2GB  : ZMINV,ZMAXV,ZMEANV ',
!    &    ZMINV,ZMAXV,ZMEANV


!*       WRITE SURFACE FIELDS

!  GIVE THE CODE OF THE U COMPONENT OF 10m WIND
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
CALL GRIBEX(ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
            &ZBUFU,KLENG,KUG,KLENG,IWORD,'C',IERR)

IF (IERR > 0) THEN
  WRITE(NULOUT,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
  CALL ABOR1(' PB IN WVRG2GB (GRIBEX) ')
ENDIF

!  GIVE THE CODE OF THE V COMPONENT OF 10m WIND
IGRIBCD=166

CALL PREGRBENC(IGRIBCD,0,'GG','SFC',&
 & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
 & ZDUMMY)


ISEC1(6)=166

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
CALL GRIBEX(ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
            &ZBUFV,KLENG,KVG,KLENG,IWORD,'C',IERR)

IF (IERR > 0) THEN
  WRITE(NULOUT,'(A,I3)')' RETURN CODE FOR GRIBEX ',IERR
  CALL ABOR1(' PB IN WVRG2GB (GRIBEX) ')
ENDIF

!       WRITE(0,*) ' WVXF2GB  : ZMINU,ZMAXU,ZMEANU A',
!    &    ZMINU,ZMAXU,ZMEANU,' myproc=',myproc
!       WRITE(0,*) ' WVXF2GB  : ZMINV,ZMAXV,ZMEANV A',
!    &    ZMINV,ZMAXV,ZMEANV,' myproc=',myproc
!       WRITE(NULOUT,*) ' WVXF2GB  : ZMINU,ZMAXU,ZMEANU A',
!    &    ZMINU,ZMAXU,ZMEANU
!       WRITE(NULOUT,*) ' WVXF2GB  : ZMINV,ZMAXV,ZMEANV A',
!    &    ZMINV,ZMAXV,ZMEANV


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
