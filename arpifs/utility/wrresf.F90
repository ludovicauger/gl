SUBROUTINE WRRESF

!**** *WRRESF*  - write restart files

!     Purpose.
!     --------
!     Write a set of restart files:
!       (1) spectral fields
!       (2) upper-air grid-point fields (t-dt)
!       (3) surface fields
!       (4) upper-air grid-point fields (t)
!       (5) cumulated fluxes
!       (6) instantaneous fluxes
!       (7) restart control file

!**   Interface.
!     ----------
!        *CALL* *WRRESF

!        Explicit arguments :      None.
!        --------------------

!        Implicit arguments :      None.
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
!        David Dent *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-04-06
!        Modified : 92-06-04 V. Ducrocq and R. El Khatib (restart with physics)
!        Modified : 92-11-19 R. El Khatib (restart on cumulated fluxes)
!        Modified : 93-04-09 : time stamp controled by LSDHM
!        Modified : 93-09-06 R. El Khatib (restart on instantaneous fluxes)
!        Modified : 93-07-05 M.Hamrud (DDH restart)
!        Modified : 94-05-16 M.Hamrud (Add NSTEPLPP to NAMRCF)
!        Modified : 94-10-27 M.Hamrud (Restart for upper-air t grid-point)
!        Modified : 95-06-06 L. Isaksen (Reordering of spectral arrays)
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of LRPOLE in YOMCT0.
!          - removal of code under LRPOLE.
!        Modified : 00-09-01 D.Dent: convert from MPE to MPL
!        Modified : 01-06-13 R. El Khatib ISP restart + fix
!        Modified : 01-08-07 by R. El Khatib - Pruning options
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        Modified : 02-06-10 by D.Dent - Additional file for GP fields
!                                        and  LFASTRES option
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified : 04-08-12 R. El Khatib Bugfixes
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   , ONLY : NULOUT   ,NULRCF   ,NPPPSH
USE YOMCT0   , ONLY : NPROC    ,NPRGPNS, NPRGPEW, NPRTRW   ,NPRTRV
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : NFLEVG   ,NPROMA   ,&
 & NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D     ,&
 & NGPBLKS  ,NSMAX  
USE YOMSP    , ONLY : SPA3     ,SPA2
USE YOMDPHY  , ONLY : NGP
USE YOMIOS   , ONLY : CIOSPRF  ,CIOTMRF  ,CIOSURF  ,CIOFURF  ,CIODDHRF ,&
 & CIOXURF  ,CFRCF    ,CIOGUARF ,CIOISPRF ,CIOGXTRARF  
USE YOMOP    , ONLY : LINC
USE YOMDYN   , ONLY : TSTEP
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMGPPB  , ONLY : GPPBUF
USE YOMRES   , ONLY : JPNRF    ,CRFTIME  ,CTIME    ,CSTEP    ,&
 & N1RFS    ,N2RFS    ,LSDHM, LFASTRES  
USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
USE YOMGFUB  , ONLY : GFUBUF
USE YOMXFU   , ONLY : NFDXFU   ,LXFU
USE YOMXFUB  , ONLY : XFUBUF
USE YOMLDDH  , ONLY : LSDDH
USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1
USE YOMGRB   , ONLY : NSTEPLPP
USE YOMGFL   , ONLY : GFL,GFLSLP
USE YOM_YGFL , ONLY : YGFL
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NPTRLL   ,&
 & NBSETLEV ,NBSETSP,  LSPLIT  
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMTAG   , ONLY : MTAGDISTSP
USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
USE YOMMASS  , ONLY : GMASSI   ,GMASS0   ,GMASS9
USE YOMPPC   , ONLY : LMOVPH
USE YOMSLPHY , ONLY : SAVTEND, NVTEND, LSLPHY
USE YOMRADF  , ONLY : EMTD, TRSW, EMTC, TRSC, &
 & SRSWD    ,SRSWDCS ,EDRO  
USE YOEPHY   , ONLY : LEPHYS
USE YOMGMV   , ONLY : GMV,GMVS,YT0,YT9
USE MPL_MODULE
USE YOMGSTATS, ONLY : LSYNCSTATS

!     ------------------------------------------------------------------

IMPLICIT NONE

#include "namrcf.h"

CHARACTER (LEN = 80) ::  CLFN
CHARACTER (LEN = 5) ::   CL_CMYPROC
CHARACTER (LEN = 80) ::  CLFNISP
CHARACTER (LEN = 200) ::  CLSHELL

REAL(KIND=JPRB) :: ZSP(NSPEC2G)
REAL(KIND=JPRB) :: ZSP1(NSPEC2G)
REAL(KIND=JPRB) :: ZREAL(NGPTOTMX)
REAL(KIND=JPRB) :: ZREAL2(NGPTOTMX,4)
REAL(KIND=JPRB) :: ZBUF(NGPTOTG)
REAL(KIND=JPRB), ALLOCATABLE :: ZGPAUX(:,:)

INTEGER(KIND=JPIM) :: I1,I2,I3,I4,I5,I6,I7,I8,IDAY, IEND, IFCTIM, IFLDT9, IHOUR, &
 & IINC, ILEN, ILOCLV, IMAXFLDS, IMIN, INUM, IPCT, IRCV, IRET, &
 & ISND, IST, IT, ITAG, ITEMP, IUNIT, J, JA, JF, JLEV, JSTGLO, &
 & JVAR, IBLK, IFLD, ILEV, II  ,ISP  ,JM  ,JN, IBL  
LOGICAL :: LLEXIST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

#include "abor1.intfb.h"
#include "ddhsnd.intfb.h"
#include "orcvgpf.intfb.h"
#include "osndgpf.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

!*       1.    PREAMBLE
!              --------

!        1.1   FIND TIME STAMP

IF (LHOOK) CALL DR_HOOK('WRRESF',0,ZHOOK_HANDLE)
IF (LSDHM) THEN
  IFCTIM=(NSTEP*TSTEP+0.5_JPRB)/60.0_JPRB
  IDAY =IFCTIM/24/60
  IHOUR=IFCTIM/60-IDAY*24
  IMIN =IFCTIM-IDAY*24*60-IHOUR*60
  WRITE(CTIME,'(I4.4,I2.2,I2.2)') IDAY,IHOUR,IMIN
ELSE
  IF (LINC) THEN
    IINC=NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
  ELSE
    IINC=NSTEP
  ENDIF
  WRITE(CTIME,'(''+'',I4.4,''   '')') IINC
ENDIF
IT=INDEX(CTIME,' ')-1

!     ------------------------------------------------------------------

!*       2.    WRITE SPECTRAL DATA
!              -------------------

I1=INDEX(CIOSPRF,' ')-1

IF (LFASTRES) THEN
  WRITE(CL_CMYPROC,'(A1,I4.4)')'.',MYPROC
ELSE
  CL_CMYPROC=''
ENDIF
CLFN=CIOSPRF(1:I1)//CTIME(1:IT)//CL_CMYPROC
WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)') CLFN

IF( MYPROC == 1 .OR. LFASTRES )THEN
  CALL PBOPEN(IUNIT,CLFN,'W',IRET)
  IF( IRET /= 0 )THEN
    WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - SPA,",&
     & " IRET=",I3," FILE=",A)')IRET,CLFN  
    CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - SPA')
  ENDIF
ENDIF

IF (.NOT.LFASTRES) THEN

! Write out SPA3, a field at a time......................

  DO JVAR=1,NS3D
    DO JLEV=1,NFLEVG

! Send spectral field to processor 1

      IF( NBSETLEV(JLEV) == MYSETV )THEN
        IF( NSPEC2 > 0 )THEN
          ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
          ZSP(1:NSPEC2)=SPA3(ILOCLV,1:NSPEC2,JVAR)
          ISND=1
          ITAG=MTAGDISTSP+((JVAR-1)*NFLEVG+JLEV)*NPROC+MYPROC
          IF( NPROC > 1 )THEN
            CALL MPL_SEND(ZSP(1:NSPEC2),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             & CDSTRING='WRRESF:')  
          ENDIF
        ENDIF
      ENDIF

! Receive spectral field

      IF( MYPROC == 1 )THEN
        DO JA=1,NPRTRW
          ILEN = NPOSSP(JA+1)-NPOSSP(JA)
          IF( ILEN > 0 )THEN
            CALL SET2PE(IRCV,0,0,JA,NBSETLEV(JLEV))
            ITAG = MTAGDISTSP+((JVAR-1)*NFLEVG+JLEV)*NPROC+IRCV
            IF( NPROC > 1 )THEN
              CALL MPL_RECV(ZSP(NPOSSP(JA):NPOSSP(JA+1)-1), &
               & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRRESF:')  
            ENDIF
          ENDIF
        ENDDO

!     Reorder spectral field

        II = 0
        DO JM=0,NSMAX
          DO JN=JM,NSMAX
            ISP = NDIM0G(JM)+(JN-JM)*2
            ZSP1(II+1) = ZSP(ISP)
            ISP = ISP+1
            IF(JM /= 0) THEN
              ZSP1(II+2) = ZSP(ISP)
            ELSE
              ZSP1(II+2) = 0.0_JPRB
            ENDIF
            II = II+2
          ENDDO
        ENDDO

! Write out spectral field

        CALL PBWRITE(IUNIT,ZSP1,NSPEC2G*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - SPA3')
        ENDIF
      ENDIF

! Wait for output to complete before going on to next field

      IF( NPROC > 1 )THEN
        IF (.NOT.LSYNCSTATS) CALL GSTATS(720,0)
        CALL MPL_BARRIER(CDSTRING='WRRESF:')
        IF (.NOT.LSYNCSTATS) CALL GSTATS(720,1)
      ENDIF
    ENDDO
  ENDDO

! Write out SPA2, a field at a time......................

  DO JVAR=1,NS2D

! Send spectral field to processor 1

    IF( NBSETSP == MYSETV )THEN
      IF( NSPEC2 > 0 )THEN
        ZSP(1:NSPEC2)=SPA2(1:NSPEC2,JVAR)
        ISND=1
        ITAG=MTAGDISTSP+(JVAR-1)*NPROC+MYPROC
        IF( NPROC > 1 )THEN
          CALL MPL_SEND(ZSP(1:NSPEC2),KDEST=NPRCIDS(ISND),KTAG=ITAG, &
           & CDSTRING='WRRESF:')  
        ENDIF
      ENDIF
    ENDIF
  
! Receive spectral field

    IF( MYPROC == 1 )THEN
      DO JA=1,NPRTRW
        ILEN = NPOSSP(JA+1)-NPOSSP(JA)
        IF( ILEN > 0 )THEN
          CALL SET2PE(IRCV,0,0,JA,NBSETSP)
          ITAG = MTAGDISTSP+(JVAR-1)*NPROC+IRCV
          IF( NPROC > 1 )THEN
            CALL MPL_RECV(ZSP(NPOSSP(JA):NPOSSP(JA+1)-1), &
             & KSOURCE=NPRCIDS(IRCV),KTAG=ITAG,CDSTRING='WRRESF:')  
          ENDIF
        ENDIF
      ENDDO

!     Reorder spectral field

      ZSP1(1:NSPEC2G)=0.0
      II = 0
      DO JM=0,NSMAX
        DO JN=JM,NSMAX
          ISP = NDIM0G(JM)+(JN-JM)*2
          ZSP1(II+1) = ZSP(ISP)
          ISP = ISP+1
          IF(JM /= 0) THEN
            ZSP1(II+2) = ZSP(ISP)
          ELSE
            ZSP1(II+2) = 0.0_JPRB
          ENDIF
          II = II+2
        ENDDO
      ENDDO

! Write out spectral field

      CALL PBWRITE(IUNIT,ZSP1,NSPEC2G*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - SPA2')
      ENDIF
    ENDIF

! Wait for output to complete before going on to next field

    IF( NPROC > 1 )THEN
      IF (.NOT.LSYNCSTATS) CALL GSTATS(720,0)
      CALL MPL_BARRIER(CDSTRING='WRRESF:')
      IF (.NOT.LSYNCSTATS) CALL GSTATS(720,1)
    ENDIF
  
  ENDDO

ELSE

!    LFASTRES : each MPI process writes directly to a unique file

  CALL PBWRITE(IUNIT,SPA3,SIZE(SPA3)*NREALEN,IRET)
  IF( IRET < 0 )THEN
    CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - SPA3')
  ENDIF
  CALL PBWRITE(IUNIT,SPA2,SIZE(SPA2)*NREALEN,IRET)
  IF( IRET < 0 )THEN
    CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - SPA2')
  ENDIF

ENDIF

IF( MYPROC == 1 .OR. LFASTRES )THEN
  CALL PBCLOSE(IUNIT,IRET)
  IF( IRET /= 0 )THEN
    CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - SPA')
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       3.    WRITE UPPER-AIR AND SURFACE DATA
!              --------------------------------

IPCT=1
IMAXFLDS=MAX(NGP,NFDCFU,NFDXFU)
ALLOCATE (ZGPAUX(NPROMA,IMAXFLDS))

I2=INDEX(CIOTMRF,' ')-1

CLFN=CIOTMRF(1:I2)//CTIME(1:IT)//CL_CMYPROC
WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

IF( MYPROC == 1 .OR. LFASTRES )THEN
  CALL PBOPEN(IUNIT,CLFN,'W',IRET)
  IF( IRET /= 0 )THEN
    WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - GT9,",&
     & " IRET=",I3," FILE=",A)')IRET,CLFN  
    CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - GT9')
  ENDIF
ENDIF

IF( LFASTRES ) THEN

  DO JSTGLO=1,NGPTOT,NPROMA

    IBL=(JSTGLO-1)/NPROMA+1
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    IFLDT9=YT9%NDIM*NFLEVG
    IF (IFLDT9 > 0) THEN
      CALL PBWRITE(IUNIT,GMV(1,1,YT0%NDIM+1,IBL),IFLDT9*NPROMA*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GMV9')
      ENDIF
    ENDIF
    IFLDT9=YT9%NDIMS
    IF (IFLDT9 > 0) THEN
      CALL PBWRITE(IUNIT,GMVS(1,YT0%NDIMS+1,IBL),IFLDT9*NPROMA*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GMVS9')
      ENDIF
    ENDIF
    IFLDT9=YGFL%NDIM9*NFLEVG
    IF (IFLDT9 > 0) THEN
      CALL PBWRITE(IUNIT,GFL(1,1,YGFL%NDIM0+1,IBL),IFLDT9*NPROMA*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GFL')
      ENDIF
    ENDIF
  
  ENDDO

ELSE 

!   Send gridpoint field to processor 1 (GMV)
  DO JF=1,YT9%NDIM
    DO JLEV=1,NFLEVG
      DO JSTGLO=1,NGPTOT,NPROMA
        IBL=(JSTGLO-1)/NPROMA+1
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        DO J=IST,IEND
          ZREAL(J+JSTGLO-1)=GMV(J,JLEV,YT0%NDIM+JF,IBL)
        ENDDO
      ENDDO

      CALL OSNDGPF(ZREAL,1)

! Receive gridpoint field and write out

      IF( MYPROC == 1 )THEN
        CALL ORCVGPF(ZBUF,ZREAL)
        CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GT9')
        ENDIF
      ENDIF

! Wait for output to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPL_BARRIER(CDSTRING='WRRESF:')
      ENDIF
    ENDDO
  ENDDO
!   Send gridpoint field to processor 1 (GMVS)
  DO JF=1,YT9%NDIMS
    DO JSTGLO=1,NGPTOT,NPROMA
      IBL=(JSTGLO-1)/NPROMA+1
      IST=1
      IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
      DO J=IST,IEND
        ZREAL(J+JSTGLO-1)=GMVS(J,YT0%NDIMS+JF,IBL)
      ENDDO
    ENDDO

    CALL OSNDGPF(ZREAL,1)

! Receive gridpoint field and write out

    IF( MYPROC == 1 )THEN
      CALL ORCVGPF(ZBUF,ZREAL)
      CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GT9')
      ENDIF
    ENDIF

! Wait for output to complete before going on to next field

    IF( NPROC > 1 )THEN
      IF (.NOT.LSYNCSTATS) CALL GSTATS(720,0)
      CALL MPL_BARRIER(CDSTRING='WRRESF:')
      IF (.NOT.LSYNCSTATS) CALL GSTATS(720,1)
    ENDIF
  ENDDO

!   Send gridpoint field to processor 1 (GFL)

  DO JF=1,YGFL%NDIM9
    DO JLEV=1,NFLEVG
      DO JSTGLO=1,NGPTOT,NPROMA
        IBL=(JSTGLO-1)/NPROMA+1
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        DO J=IST,IEND
          ZREAL(J+JSTGLO-1)=GFL(J,JLEV,YGFL%NDIM0+JF,IBL)
        ENDDO
      ENDDO

      CALL OSNDGPF(ZREAL,1)

! Receive gridpoint field and write out

      IF( MYPROC == 1 )THEN
        CALL ORCVGPF(ZBUF,ZREAL)
        CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GT9')
        ENDIF
      ENDIF

! Wait for output to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPL_BARRIER(CDSTRING='WRRESF:')
      ENDIF
    ENDDO
  ENDDO

ENDIF
  
IF( MYPROC == 1 .OR. LFASTRES )THEN
  CALL PBCLOSE(IUNIT,IRET)
  IF( IRET /= 0 )THEN
    CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - GT9')
  ENDIF
ENDIF

!*       3.2   WRITE SURFACE GRID-POINT DATA

I3=INDEX(CIOSURF,' ')-1

CLFN=CIOSURF(1:I3)//CTIME(1:IT)//CL_CMYPROC
WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

IF( MYPROC == 1 .OR. LFASTRES )THEN
  CALL PBOPEN(IUNIT,CLFN,'W',IRET)
  IF( IRET /= 0 )THEN
    WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - GPP,",&
     & " IRET=",I3," FILE=",A)')IRET,CLFN  
    CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - GPP')
  ENDIF
ENDIF

IF( LFASTRES ) THEN

  DO JSTGLO=1,NGPTOT,NPROMA
    IST=1
    IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
    CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGPAUX)
    CALL PBWRITE(IUNIT,ZGPAUX,NPROMA*NGP*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GPP')
    ENDIF
  ENDDO

ELSE

  DO JF=1,NGP

!   Send gridpoint field to processor 1
!   To avoid the need for a full temporary copy of GPPBUF it
!   is necessary to read GPPBUF for every field sent. I.e. the
!   help array is dimensioned using NPROMA : ZGPAUX(NPROMA,NGP)

    DO JSTGLO=1,NGPTOT,NPROMA
      IST=1
      IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
      CALL SC2RDG(GPPBUF,IPCT,JSTGLO,IST,IEND,ZGPAUX)
    
      DO J=IST,IEND
        ZREAL(J+JSTGLO-1)=ZGPAUX(J,JF)
      ENDDO
    ENDDO

    CALL OSNDGPF(ZREAL,1)

!   Receive gridpoint field and write out
    
    IF( MYPROC == 1 )THEN
      CALL ORCVGPF(ZBUF,ZREAL)
      CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GPP')
      ENDIF
    ENDIF

!   Wait for output to complete before going on to next field

    IF( NPROC > 1 )THEN
      IF (.NOT.LSYNCSTATS) CALL GSTATS(720,0)
      CALL MPL_BARRIER(CDSTRING='WRRESF:')
      IF (.NOT.LSYNCSTATS) CALL GSTATS(720,1)
    ENDIF
  ENDDO

ENDIF

IF( MYPROC == 1 .OR. LFASTRES )THEN
  CALL PBCLOSE(IUNIT,IRET)
  IF( IRET /= 0 )THEN
    CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - GPP')
  ENDIF
ENDIF

!*       3.3   WRITE UPPER-AIR T GRID-POINT DATA

IF(YGFL%NUMGPFLDS > 0) THEN
  I4=INDEX(CIOGUARF,' ')-1

  CLFN=CIOGUARF(1:I4)//CTIME(1:IT)//CL_CMYPROC
  WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBOPEN(IUNIT,CLFN,'W',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - GPUA,",&
       & " IRET=",I3," FILE=",A)')IRET,CLFN  
      CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - GPUA')
    ENDIF
  ENDIF

  IF( LFASTRES ) THEN
    DO JSTGLO=1,NGPTOT,NPROMA
      IBL=(JSTGLO-1)/NPROMA+1
      CALL PBWRITE(IUNIT,GFL(1,1,1,IBL),NPROMA*YGFL%NUMGPFLDS*NFLEVG*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GFL T0')
      ENDIF
    ENDDO

  ELSE
    DO JF=1,YGFL%NUMGPFLDS
      DO JLEV=1,NFLEVG

!   Send gridpoint field to processor 1

        DO JSTGLO=1,NGPTOT,NPROMA
          IST=1
          IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          IBL=(JSTGLO-1)/NPROMA+1
          DO J=IST,IEND
            ZREAL(J+JSTGLO-1)=GFL(J,JLEV,JF,IBL)
          ENDDO
        ENDDO

        CALL OSNDGPF(ZREAL,1)

! Receive gridpoint field and write out

        IF( MYPROC == 1 )THEN
          CALL ORCVGPF(ZBUF,ZREAL)
          CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GPUA')
          ENDIF
        ENDIF

! Wait for output to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPL_BARRIER(CDSTRING='WRRESF:')
        ENDIF
      ENDDO
    ENDDO
  ENDIF

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - GPUA')
    ENDIF
  ENDIF

ENDIF

!*       3.4  WRITE CUMULATED AND INSTANTANEOUS FLUXES GRID-POINT DATA

IF (LCUMFU) THEN
  I5=INDEX(CIOFURF,' ')-1

  CLFN=CIOFURF(1:I5)//CTIME(1:IT)//CL_CMYPROC
  WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBOPEN(IUNIT,CLFN,'W',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - GFU,",&
       & " IRET=",I3," FILE=",A)')IRET,CLFN  
      CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - GFU')
    ENDIF
  ENDIF

  DO JF=1,NFDCFU

! Send gridpoint field to processor 1
! To avoid the need for a full temporary copy of GFUBUF it
! is necessary to read GFUBUF for every field sent. I.e. the
! help array is dimensioned using NPROMA : ZGPAUX(NPROMA,NFDCFU)

    IF( LFASTRES ) THEN

      DO JSTGLO=1,NGPTOT,NPROMA
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        CALL SC2RDG(GFUBUF,IPCT,JSTGLO,IST,IEND,ZGPAUX)
        CALL PBWRITE(IUNIT,ZGPAUX,NPROMA*NGPTOT*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GFU')
        ENDIF
      ENDDO

    ELSE

      DO JSTGLO=1,NGPTOT,NPROMA
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        CALL SC2RDG(GFUBUF,IPCT,JSTGLO,IST,IEND,ZGPAUX)
      
        DO J=IST,IEND
          ZREAL(J+JSTGLO-1)=ZGPAUX(J,JF)
        ENDDO
      ENDDO

      CALL OSNDGPF(ZREAL,1)
      
!   Receive gridpoint field and write out

      IF( MYPROC == 1 )THEN
        CALL ORCVGPF(ZBUF,ZREAL)
        CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GFU')
        ENDIF
      ENDIF

!   Wait for output to complete before going on to next field

      IF( NPROC > 1 )THEN
        IF (.NOT.LSYNCSTATS) CALL GSTATS(720,0)
        CALL MPL_BARRIER(CDSTRING='WRRESF:')
        IF (.NOT.LSYNCSTATS) CALL GSTATS(720,1)
      ENDIF

    ENDIF

  ENDDO

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - GFU')
    ENDIF
  ENDIF
  
ENDIF

IF (LXFU) THEN
  I6=INDEX(CIOXURF,' ')-1

  CLFN=CIOXURF(1:I6)//CTIME(1:IT)//CL_CMYPROC
  WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBOPEN(IUNIT,CLFN,'W',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - XFU,",&
       & " IRET=",I3," FILE=",A)')IRET,CLFN  
      CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - XFU')
    ENDIF
  ENDIF

  DO JF=1,NFDXFU

! Send gridpoint field to processor 1
! To avoid the need for a full temporary copy of XFUBUF it
! is necessary to read XFUBUF for every field sent. I.e. the
! help array is dimensioned using NPROMA : ZGPAUX(NPROMA,NFDXFU)

    IF( LFASTRES ) THEN

      DO JSTGLO=1,NGPTOT,NPROMA
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        CALL SC2RDG(XFUBUF,IPCT,JSTGLO,IST,IEND,ZGPAUX)
        CALL PBWRITE(IUNIT,ZGPAUX,NPROMA*NGPTOT*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XFU')
        ENDIF
      ENDDO

    ELSE

      DO JSTGLO=1,NGPTOT,NPROMA
        IST=1
        IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        CALL SC2RDG(XFUBUF,IPCT,JSTGLO,IST,IEND,ZGPAUX)
      
        DO J=IST,IEND
          ZREAL(J+JSTGLO-1)=ZGPAUX(J,JF)
        ENDDO
      ENDDO

      CALL OSNDGPF(ZREAL,1)

!   Receive gridpoint field and write out

      IF( MYPROC == 1 )THEN
        CALL ORCVGPF(ZBUF,ZREAL)
        CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XFU')
        ENDIF
      ENDIF

!   Wait for output to complete before going on to next field

      IF( NPROC > 1 )THEN
        IF (.NOT.LSYNCSTATS) CALL GSTATS(720,0)
        CALL MPL_BARRIER(CDSTRING='WRRESF:')
        IF (.NOT.LSYNCSTATS) CALL GSTATS(720,1)
      ENDIF

    ENDIF

  ENDDO

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - XFU')
    ENDIF
  ENDIF

ENDIF

IF (ALLOCATED(ZGPAUX)) DEALLOCATE(ZGPAUX)

!*       3.41  WRITE ADDITIONAL TENDENCIES AND RADIATION FIELD DATA

IF (LEPHYS) THEN

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    I8=INDEX(CIOGXTRARF,' ')-1
    CLFN=CIOGXTRARF(1:I8)//CTIME(1:IT)//CL_CMYPROC
    WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN
    CALL PBOPEN(IUNIT,CLFN,'W',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - XTRA,",&
       & " IRET=",I3," FILE=",A)')IRET,CLFN  
      CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - XTRA')
    ENDIF
  ENDIF

! Send gridpoint field to processor 1

  IF (LSLPHY) THEN

    IF( LFASTRES ) THEN

      CALL PBWRITE(IUNIT,SAVTEND,SIZE(SAVTEND)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - SAVTEND')
      ENDIF
      IF(ALLOCATED(GFLSLP)) THEN
        IF(SIZE(GFLSLP) > 0) THEN
          CALL PBWRITE(IUNIT,GFLSLP,SIZE(GFLSLP)*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GFLSLP')
          ENDIF
        ENDIF
      ENDIF

    ELSE

      DO ILEV=1,NFLEVG
        DO IFLD=1,NVTEND
          IST=1
          DO IBLK=1,NGPBLKS
            IEND=MIN(NPROMA,NGPTOT-(IST-1))
            DO J=1,IEND
              ZREAL(J+IST-1)=SAVTEND(J,ILEV,IFLD,IBLK)
            ENDDO
            IST=IST+NPROMA
          ENDDO

          CALL OSNDGPF(ZREAL,1)

!         Receive gridpoint field and write out

          IF( MYPROC == 1 )THEN
            CALL ORCVGPF(ZBUF,ZREAL)
            CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
            IF( IRET < 0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
            ENDIF
          ENDIF

!         Wait for output to complete before going on to next field

          IF( NPROC > 1 )THEN
            CALL MPL_BARRIER(CDSTRING='WRRESF:')
          ENDIF

        ENDDO

        DO IFLD=1,YGFL%NUMFLDSSLP
          IST=1
          DO IBLK=1,NGPBLKS
            IEND=MIN(NPROMA,NGPTOT-(IST-1))
            DO J=1,IEND
              ZREAL(J+IST-1)=GFLSLP(J,ILEV,IFLD,IBLK)
            ENDDO
            IST=IST+NPROMA
          ENDDO

          CALL OSNDGPF(ZREAL,1)

!         Receive gridpoint field and write out

          IF( MYPROC == 1 )THEN
            CALL ORCVGPF(ZBUF,ZREAL)
            CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
            IF( IRET < 0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
            ENDIF
          ENDIF

!         Wait for output to complete before going on to next field

          IF( NPROC > 1 )THEN
            CALL MPL_BARRIER(CDSTRING='WRRESF:')
          ENDIF

        ENDDO
      ENDDO

    ENDIF

  ENDIF

  IF( LFASTRES ) THEN

    CALL PBWRITE(IUNIT,EMTD,SIZE(EMTD)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
    ENDIF
    CALL PBWRITE(IUNIT,TRSW,SIZE(TRSW)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
    ENDIF
    CALL PBWRITE(IUNIT,EMTC,SIZE(EMTC)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
    ENDIF
    CALL PBWRITE(IUNIT,TRSC,SIZE(TRSC)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
    ENDIF
    CALL PBWRITE(IUNIT,SRSWDCS,SIZE(SRSWDCS)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
    ENDIF
    CALL PBWRITE(IUNIT,SRSWD,SIZE(SRSWD)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
    ENDIF
    CALL PBWRITE(IUNIT,EDRO,SIZE(EDRO)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
    ENDIF

  ELSE

    DO ILEV=1,NFLEVG+1
      IST=1
      DO IBLK=1,NGPBLKS
        IEND=MIN(NPROMA,NGPTOT-(IST-1))
        DO J=1,IEND
          ZREAL2(J+IST-1,1)=EMTD(J,ILEV,IBLK)
          ZREAL2(J+IST-1,2)=TRSW(J,ILEV,IBLK)
          ZREAL2(J+IST-1,3)=EMTC(J,ILEV,IBLK)
          ZREAL2(J+IST-1,4)=TRSC(J,ILEV,IBLK)
        ENDDO
        IST=IST+NPROMA
      ENDDO

      DO J=1,4
        CALL OSNDGPF(ZREAL2(1,J),1)

!       Receive gridpoint field and write out

        IF( MYPROC == 1 )THEN
          CALL ORCVGPF(ZBUF,ZREAL2(1,J))
          CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
          ENDIF
        ENDIF
      ENDDO
    ENDDO

    IST=1
    DO IBLK=1,NGPBLKS
      IEND=MIN(NPROMA,NGPTOT-(IST-1))
      DO J=1,IEND
        ZREAL2(J+IST-1,1)=SRSWDCS(J,IBLK)
        ZREAL2(J+IST-1,2)=SRSWD(J,IBLK)
        ZREAL2(J+IST-1,3)=EDRO(J,IBLK)
      ENDDO
      IST=IST+NPROMA
    ENDDO

    DO J=1,3
      CALL OSNDGPF(ZREAL2(1,J),1)

!     Receive gridpoint field and write out

      IF( MYPROC == 1 )THEN
        CALL ORCVGPF(ZBUF,ZREAL2(1,J))
        CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XTRA')
        ENDIF
      ENDIF
    ENDDO

  ENDIF

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - XTRA')
    ENDIF
  ENDIF

ENDIF

!*       3.5  WRITE DDH DATA

IF (LSDDH ) THEN
  I7=INDEX(CIODDHRF,' ')-1

  CLFN=CIODDHRF(1:I7)//CTIME(1:IT)//CL_CMYPROC
  WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBOPEN(IUNIT,CLFN,'W',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - DDH,",&
       & " IRET=",I3," FILE=",A)')IRET,CLFN  
      CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - DDH')
    ENDIF

    CALL PBWRITE(IUNIT,NPRTRW,NINTLEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - DDH/NPRTRW')
    ENDIF
    CALL PBWRITE(IUNIT,NPRTRV,NINTLEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - DDH/NPRTRV')
    ENDIF
  ENDIF

  CALL DDHSND(HDCVB0,SIZE(HDCVB0),IUNIT)
  CALL DDHSND(HDCVB1,SIZE(HDCVB1),IUNIT)
  CALL DDHSND(HDCS0 ,SIZE(HDCS0 ),IUNIT)
  CALL DDHSND(HDCS1 ,SIZE(HDCS1 ),IUNIT)

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - DDH')
    ENDIF
  ENDIF

ENDIF

!*       3.6 WRITE ISP DATA

IF (LMOVPH) THEN
  CLFN=TRIM(CIOISPRF)//TRIM(CTIME)//CL_CMYPROC
  WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)') CLFN
  IF( MYPROC == 1 )THEN
    INQUIRE(NPPPSH,OPENED=LLEXIST)
    IF (LLEXIST) THEN
      INQUIRE(NPPPSH,NAME=CLFNISP)
      CLOSE(NPPPSH)
      WRITE(CLSHELL,'(''/bin/cp '',A,'' '',A)') TRIM(CLFNISP),TRIM(CLFN)
      CALL SYSTEM(CLSHELL)
      OPEN(NPPPSH,FORM='UNFORMATTED',POSITION='APPEND')
    ENDIF
  ENDIF
  IF (NPROC > 1) THEN
    IF (.NOT.LSYNCSTATS) CALL GSTATS(720,0)
    CALL MPL_BARRIER(CDSTRING='WRRESF:')
    IF (.NOT.LSYNCSTATS) CALL GSTATS(720,1)
  ENDIF
ENDIF

!     ------------------------------------------------------------------

!*       4.    WRITE RESTART CONTROL FILE
!              --------------------------

IF( MYPROC == 1) THEN

!        4.1   MODIFY CONTENTS OF NAMELIST

  WRITE(CSTEP,'(I8)') NSTEP
  IPRGPNSRES=NPRGPNS
  IPRGPEWRES=NPRGPEW
  IPRTRWRES =NPRTRW 
  IPRTRVRES =NPRTRV 
  LLSPLITRES=LSPLIT
  LLFASTRES=LFASTRES

!        4.2   WRITE FILE

  OPEN  (NULRCF,FILE=CFRCF,DELIM="QUOTE")
  WRITE (NULRCF,NAMRCF)
  CLOSE (NULRCF,STATUS='KEEP')
  WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART CONTROL FILE '',A)')CFRCF
ENDIF

!     ------------------------------------------------------------------

!*       5.    CONTROL NUMBER OF RESTART FILES
!              -------------------------------

!        5.1   HOW MANY EXIST NOW?

IF(N2RFS >= N1RFS) THEN
  INUM=N2RFS-N1RFS
ELSE
  INUM=JPNRF+N2RFS-N1RFS
ENDIF
IF((MYPROC == 1 .OR. LFASTRES) .AND.INUM >= 1) THEN

!           5.2   TIME TO DELETE THE OLDEST SET

  ITEMP=99
  OPEN (ITEMP,FILE=CIOSPRF(1:I1)//CRFTIME(N1RFS)//CL_CMYPROC)
  CLOSE(ITEMP,STATUS='DELETE')
  OPEN (ITEMP,FILE=CIOTMRF(1:I2)//CRFTIME(N1RFS)//CL_CMYPROC)
  CLOSE(ITEMP,STATUS='DELETE')
  OPEN (ITEMP,FILE=CIOSURF(1:I3)//CRFTIME(N1RFS)//CL_CMYPROC)
  CLOSE(ITEMP,STATUS='DELETE')
!!$  IF(LGPUA) THEN
!!$    OPEN (ITEMP,FILE=CIOGUARF(1:I4)//CRFTIME(N1RFS)//CMYPROC)
!!$    CLOSE(ITEMP,STATUS='DELETE')
!!$  ENDIF
  IF(LCUMFU) THEN
    OPEN (ITEMP,FILE=CIOFURF(1:I5)//CRFTIME(N1RFS)//CL_CMYPROC)
    CLOSE(ITEMP,STATUS='DELETE')
  ENDIF
  IF(LXFU) THEN
    OPEN (ITEMP,FILE=CIOXURF(1:I6)//CRFTIME(N1RFS)//CL_CMYPROC)
    CLOSE(ITEMP,STATUS='DELETE')
  ENDIF
  IF(LSDDH ) THEN
    OPEN (ITEMP,FILE=CIODDHRF(1:I7)//CRFTIME(N1RFS)//CL_CMYPROC)
    CLOSE(ITEMP,STATUS='DELETE')
  ENDIF
  IF(LMOVPH) THEN
    OPEN (ITEMP,FILE=TRIM(CIOISPRF)//CRFTIME(N1RFS)//CL_CMYPROC)
    CLOSE(ITEMP,STATUS='DELETE')
  ENDIF
  IF (LEPHYS) THEN
    OPEN (ITEMP,FILE=CIOGXTRARF(1:I8)//CRFTIME(N1RFS)//CL_CMYPROC)
    CLOSE(ITEMP,STATUS='DELETE')
  ENDIF 
  IF(N1RFS == JPNRF) THEN
    N1RFS=1
  ELSE
    N1RFS=N1RFS+1
  ENDIF
  
ENDIF

!           5.3   ADJUST CIRCULAR BUFFER

CRFTIME(N2RFS)=CTIME
IF(N2RFS == JPNRF) THEN
  N2RFS=1
ELSE
  N2RFS=N2RFS+1
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('WRRESF',1,ZHOOK_HANDLE)
END SUBROUTINE WRRESF
