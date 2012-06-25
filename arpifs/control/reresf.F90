SUBROUTINE RERESF

!**** *RERESF*  - read  restart files

!     Purpose.
!     --------
!     Read  a set of restart files if they exist:
!       (1) spectral fields
!       (2) upper-air grid-point fields (t-dt)
!       (3) surface fields
!       (4) upper-air grid-point fields (t)
!       (5) cumulated fluxes
!       (6) instantaneous fluxes
!       (7) restart control file

!**   Interface.
!     ----------
!        *CALL* *RERESF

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
!        Modified : 93-04-13 L. Labbe (new interface for SUOROG)
!        Modified : 93-09-06 R. El Khatib (restart on instantaneous fluxes)
!        Modified : 93-07-05 M.Hamrud (DDH restart)
!        Modified : 94-05-10 M.Hamrud (Add NSTEPLPP to NAMRCF)
!        Modified : 94-10-27 M.Hamrud (Restart for upper-air t grid-point)
!        Modified : 95-06-06 L.Isaksen   Reordering of spectral arrays
!        Modified : 97-04-18 B.Hansen    Reset begin date for WAM.
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!        - removal of LRPOLE in YOMCT0 and code under LRPOLE.
!        Modified 00-09-01 by D.Dent : MPE to MPL conversion
!        Modified : 01-06-13 R. El Khatib (ISP restart)
!        R. El Khatib : 01-08-07 Pruning options
!        Modified : 02-06-10 by D.Dent - Additional file for GP fields
!                            LFASTRES option and improved DDH handling
!        Modified : 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning

!        Modified : 02-07-17 by P. Marquet : add VCLIA for aerosol files
!        Modified : 04-08-12 R. El Khatib Bugfixes + COPY
!        JJMorcrette 20060721 PP clear-sky PAR and TOA incident solar radiation
!        M.Hamrud      01-Jul-2006  Revised surface fields
!        JJMorcrette 20070321 Prognostic aerosols in rad and clouds
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULRCF   ,NPPPSH
USE YOMCT0   , ONLY : NSTOP    ,NPROC    ,NPRTRW   ,NPRTRV   ,&
 & NPRGPNS   ,NPRGPEW  ,LNF  
USE YOMCT2   , ONLY : NSTAR2
USE YOMDIM   , ONLY : NFLEVG    ,NGPBLKS  ,NSMAX    ,&
 & NPROMA   ,&
 & NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPOR
USE YOMDPHY  , ONLY : NTILES
USE YOMIOS   , ONLY : CIOSPRF  ,CIOTMRF  ,CIOSURF  ,CIOFURF  ,&
 & CIODDHRF ,CIOXURF  ,CFRCF    ,CIOGUARF,CIOISPRF ,&
 & CIOGXTRARF  
USE YOMDYN   , ONLY : TSTEP
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMRES   , ONLY : CTIME    ,CSTEP    ,LFASTRES ,COPY
USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
USE YOMGFUB  , ONLY : GFUBUF
USE YOMLDDH  , ONLY : LSDDH
USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1
USE YOMXFU   , ONLY : NFDXFU   ,LXFU
USE YOMXFUB  , ONLY : XFUBUF
USE YOMGRB   , ONLY : NSTEPLPP
USE YOMGFL   , ONLY : GFL,GFLSLP
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NPTRLL   ,&
 & NBSETLEV ,NBSETSP ,LSPLIT  
USE YOMMPG   , ONLY : NPOSSP   ,NDIM0G
USE YOMTAG   , ONLY : MTAGDISTSP,MTAGDDHRES
USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
USE YOEWCOU  , ONLY : NDURAT   ,LWCOU    ,CBEGDAT
USE MPL_MODULE
USE YOMPPC   , ONLY : LMOVPH
USE YOM_YGFL , ONLY : YGFL     ,YGFLC
USE YOMSLPHY , ONLY : SAVTEND  ,NVTEND   ,LSLPHY
USE STOPH_MIX , ONLY : LSTOPH, LSTOPH_CASBS, LSTOPH_SPBS
USE YOMRADF  , ONLY : EMTD     ,TRSW     ,EMTC     ,TRSC     ,TAUAER   ,&
 & SRSWD    ,SRSWDCS ,EDRO  , SRSWPAR, SRSWUVB, SRSWPARC, SRSWTINC
USE YOE_TILE_PROP , ONLY : RUSTRTI, RVSTRTI, RAHFSTI, REVAPTI, RTSKTI
USE SURFACE_FIELDS_MIX  , ONLY : GPOPER, NDIMSURFL
USE YOMOP    , ONLY : CFNDDH   ,LINC
USE YOEPHY   , ONLY : LEPHYS
USE YOEAERSRC, ONLY : LEPAERO
USE YOMGMV   , ONLY : GMV      ,GMVS     ,YT0      ,YT9
USE YOMMASS  , ONLY : GMASS0, GMASSI

!     ------------------------------------------------------------------

IMPLICIT NONE

CHARACTER (LEN = 80) ::  CLFN
CHARACTER (LEN = 5) ::   CLMYPROC
CHARACTER (LEN = 80) ::  CLFNISP
CHARACTER (LEN = 200) ::  CLSHELL
CHARACTER (LEN = 14) ::  CLNMFI
CHARACTER (LEN = 4) ::   CLNAME
CHARACTER (LEN = 6000) ::  CLDATA

REAL(KIND=JPRB) :: ZSP(NSPEC2G)
REAL(KIND=JPRB) :: ZSP1(NSPEC2G)
REAL(KIND=JPRB) :: ZREAL(NGPTOTMX)
REAL(KIND=JPRB) :: ZBUF(NGPTOTG)
REAL(KIND=JPRB), ALLOCATABLE :: ZGPAUX(:,:),ZNPROMABUF(:,:)

REAL(KIND=JPRB) :: ZDATA

INTEGER(KIND=JPIM) :: IDIST(NSPEC2G)
INTEGER(KIND=JPIM) :: IB1PAR(18)
INTEGER(KIND=JPIM),ALLOCATABLE :: IPSCOD(:)

INTEGER(KIND=JPIM) :: I, ICEND, IFLDT9, ILEN, ILOCLV, IMAXFLDS, IPCT, IPROCA, IPROCB, &
 & IRCV, IRET, ISDDH, ISND, IT, ITAG, IUNIT, IWSTEP, JA, JAER, JF, JLEV, &
 & JROC, JSTGLO, JVAR, ISTC, J, IBLK, IBL, IFLD, JGFL, ILEV, ISTEP,JN,II,JM,JNM,IEND,IINC,IUNITIN,ILENBYT,IDATA, &
 & IBYTE,ILENPS,ILENCH,ILENFP,ILENIN,ILENLG,IRSERV,IBIT,IWORD,JBLK  
INTEGER(KIND=JPIM) :: JTILE

! * PARAMETER INTEGER SCALARS:
INTEGER(KIND=JPIM),PARAMETER :: JPSCOD=500000

LOGICAL :: LLEXIST, LLFSTEP,LLOPENED, LLDAT
REAL(KIND=JPRB) :: ZSPOR(NSPEC2)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "namrcf.h"

#include "abor1.intfb.h"
#include "ddhrcv.intfb.h"
#include "gpnorm3.intfb.h"
#include "ircvgpf.intfb.h"
#include "isndgpf.intfb.h"
#include "sc2wrg.intfb.h"
#include "set2pe.intfb.h"
#include "suorog.intfb.h"
#include "surand2.intfb.h"

!     ------------------------------------------------------------------

!*       1.    READ  RESTART CONTROL FILE
!              --------------------------

IF (LHOOK) CALL DR_HOOK('RERESF',0,ZHOOK_HANDLE)
INQUIRE(FILE=CFRCF,EXIST=LLEXIST)

IF (LLEXIST) THEN

  LNF = .FALSE.
  OPEN  (NULRCF,FILE=CFRCF,DELIM="QUOTE")
  READ  (NULRCF,NAMRCF)
  CLOSE (NULRCF,STATUS='KEEP')

!        1.1   PERFORM CROSS-CHECKS ON NAMELIST VARIABLES

  IF(NPRGPNS /= IPRGPNSRES.OR.&
     & NPRGPEW /= IPRGPEWRES.OR.&
     & NPRTRW /= IPRTRWRES.OR.&
     & NPRTRV /= IPRTRVRES.OR.&
     & (LSPLIT.AND..NOT.LLSPLITRES).OR.&
     & (.NOT.LSPLIT.AND.LLSPLITRES)) THEN  
    IF(LFASTRES) THEN
!     must restart with same parallel configuration
      WRITE(NULOUT,'(A/A,I4.4/A,I4.4/A,I4.4/A,I4.4/A,L1/)') &
       & ' restart with LFASTRES=true '//&
       & 'but different parallel configuration',&
       & 'NPRGPNS=',IPRGPNSRES,&
       & 'NPRGPEW=',IPRGPEWRES,&
       & 'NPRTRW=',IPRTRWRES,&
       & 'NPRTRV=',IPRTRVRES,&
       & 'LSPLIT=',LLSPLITRES  

      CALL ABOR1('RERESF: PROBLEM IN PARALLEL RESTART')
    ENDIF
  ENDIF

!        1.2   MODIFY CONTROL VARIABLES FROM CONTENTS OF RCF

  READ(CSTEP,'(I8)') NSTAR2
  WRITE(NULOUT,'(A,I5.5)') ' READING RESTART FILES - STEP=',NSTAR2
  IT=INDEX(CTIME,' ')-1

!    ------------------------------------------------------------------

!*       3.    READ  SPECTRAL DATA
!              -------------------

  I = INDEX(CIOSPRF,' ')-1

  IF (LFASTRES) THEN
    WRITE(CLMYPROC,'(A1,I4.4)')'.',MYPROC
  ELSE
    CLMYPROC=''
  ENDIF
  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CLFN=CIOSPRF(1:I)//CTIME(1:IT)//CLMYPROC
    CALL PBOPEN(IUNIT,CLFN,'R',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - SPA,",&
       & " IRET=",I3," FILE=",A)')IRET,CLFN  
      CALL ABOR1('RERESF: PROBLEM IN PBOPEN - SPA')
    ENDIF
  ENDIF

  IF (LFASTRES) THEN

    CALL PBREAD(IUNIT,SPA3,SIZE(SPA3)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('RERESF: PROBLEM IN PBREAD - SPA3')
    ENDIF
    CALL PBREAD(IUNIT,SPA2,SIZE(SPA2)*NREALEN,IRET)
    IF( IRET < 0 )THEN
      CALL ABOR1('RERESF: PROBLEM IN PBREAD - SPA2')
    ENDIF

  ELSE
    
!   Read in SPA3, a field at a time......................

    II=0
    DO JM=0,NSMAX
      DO JN=JM,NSMAX
        IDIST(II+1)=NDIM0G(JM)+(JN-JM)*2
        IDIST(II+2)=NDIM0G(JM)+(JN-JM)*2+1
        II=II+2
      ENDDO
    ENDDO

    DO JVAR=1,NS3D
      DO JLEV=1,NFLEVG

!   Read in spectral field

        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZSP,NSPEC2G*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - SPA3')
          ENDIF

!       copy field (and reorder)

          II=0
          DO JN=0,NSMAX
            ZSP1(II+2)=0.0_JPRB
            II=II+2
          ENDDO
          DO JNM=1,NSPEC2G
            ZSP1(IDIST(JNM))=ZSP(JNM)
          ENDDO

!   Send spectral field to processors

          DO JA=1,NPRTRW
            ILEN = NPOSSP(JA+1)-NPOSSP(JA)
            IF( ILEN > 0 )THEN
              CALL SET2PE(ISND,0,0,JA,NBSETLEV(JLEV))
              ITAG = MTAGDISTSP
              IF( NPROC > 1 )THEN
                CALL MPL_SEND(ZSP1(NPOSSP(JA):NPOSSP(JA+1)-1), &
                 & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='RERESF:')  
              ENDIF
            ENDIF
          ENDDO

        ENDIF

!   Receive spectral field

        IF( NBSETLEV(JLEV) == MYSETV )THEN
          IF( NSPEC2 > 0 )THEN
            IRCV=1
            ITAG=MTAGDISTSP
            IF( NPROC > 1 )THEN
              CALL MPL_RECV(ZSP(1:NSPEC2),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
               & CDSTRING='RERESF:')  
            ENDIF
            ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
            SPA3(ILOCLV,1:NSPEC2,JVAR)=ZSP(1:NSPEC2)
          ENDIF
        ENDIF

!   Wait for input to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPL_BARRIER(CDSTRING='RERESF:')
        ENDIF
      ENDDO
    ENDDO

!   Read in SPA2, a field at a time......................

    DO JVAR=1,NS2D
      
!   Read in spectral field

      IF( MYPROC == 1 )THEN
        CALL PBREAD(IUNIT,ZSP,NSPEC2G*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - SPA2')
        ENDIF

!       copy field (and reorder)
  
        II=0
        DO JN=0,NSMAX
          ZSP1(II+2)=0.0_JPRB
          II=II+2
        ENDDO
        DO JNM=1,NSPEC2G
          ZSP1(IDIST(JNM))=ZSP(JNM)
        ENDDO

!   Send spectral field to processors

        DO JA=1,NPRTRW
          ILEN = NPOSSP(JA+1)-NPOSSP(JA)
          IF( ILEN > 0 )THEN
            CALL SET2PE(ISND,0,0,JA,NBSETSP)
            ITAG = MTAGDISTSP
            IF( NPROC > 1 )THEN
              CALL MPL_SEND(ZSP1(NPOSSP(JA):NPOSSP(JA+1)-1), &
               & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='RERESF:')  
            ENDIF
          ENDIF
        ENDDO

      ENDIF

!   Receive spectral field

      IF( NBSETSP == MYSETV )THEN
        IF( NSPEC2 > 0 )THEN
          IRCV=1
          ITAG=MTAGDISTSP
          IF( NPROC > 1 )THEN
            CALL MPL_RECV(ZSP(1:NSPEC2),KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
             & CDSTRING='RERESF:')  
          ENDIF
          SPA2(1:NSPEC2,JVAR)=ZSP(1:NSPEC2)
        ENDIF
      ENDIF

!   Wait for input to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPL_BARRIER(CDSTRING='RERESF:')
      ENDIF
    ENDDO

  ENDIF

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - SPA')
    ENDIF
  ENDIF

!        3.1   COMPUTE OROGRAPHY IN GRID SPACE

  DO II=1,NSPEC2
    ZSPOR(II)=SPOR(II)
  ENDDO

  CALL SUOROG(ZSPOR)

!     ------------------------------------------------------------------

!*       4.    READ UPPER-AIR AND SURFACE DATA
!              -------------------------------

  IPCT=1
  IMAXFLDS=MAX(NDIMSURFL,NFDCFU,NFDXFU)
!  IMAXFLDS=MAX(7,IMAXFLDS)
  ALLOCATE (ZGPAUX(NGPTOT,IMAXFLDS))
  ALLOCATE (ZNPROMABUF(NPROMA,IMAXFLDS))

!*       4.1   READ UPPER-AIR T-DT GRID-POINT DATA

  IF(NSTAR2 > 0) THEN
    LLFSTEP = .FALSE.
  ELSE
    LLFSTEP = .TRUE.
  ENDIF

  IF(.NOT.LLFSTEP) THEN

    I = INDEX(CIOTMRF,' ')-1

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CLFN=CIOTMRF(1:I)//CTIME(1:IT)//CLMYPROC
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GT9,",&
         & " IRET=",I3," FILE=",A)')IRET,CLFN  
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GT9')
      ENDIF
    ENDIF

    IF( LFASTRES ) THEN

      DO JSTGLO=1,NGPTOT,NPROMA
        IBL=(JSTGLO-1)/NPROMA+1
        ISTC=1
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)

        IFLDT9=YT9%NDIM*NFLEVG
        IF (IFLDT9 > 0) THEN
          CALL PBREAD(IUNIT,GMV(1,1,YT0%NDIM+1,IBL),IFLDT9*NPROMA*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GMV9')
          ENDIF
        ENDIF
        IFLDT9=YT9%NDIMS
        IF (IFLDT9 > 0) THEN 
          CALL PBREAD(IUNIT,GMVS(1,YT0%NDIMS+1,IBL),IFLDT9*NPROMA*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GMV9S')
          ENDIF
        ENDIF
        IFLDT9=YGFL%NDIM9*NFLEVG
        IF (IFLDT9 > 0) THEN
          CALL PBREAD(IUNIT,GFL(1,1,YGFL%NDIM0+1,IBL),IFLDT9*NPROMA*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFL9')
          ENDIF
        ENDIF

      ENDDO
      
    ELSE

      DO JF=1,YT9%NDIM
        DO JLEV=1,NFLEVG

!   Read in gridpoint field and send to processors

          IF( MYPROC == 1 )THEN
            CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
            IF( IRET < 0 )THEN
              CALL ABOR1('RERESF: PROBLEM IN PBREAD - GMV9')
            ENDIF
            CALL ISNDGPF(ZBUF,ZREAL)
          ENDIF

!   Receive gridpoint field

          CALL IRCVGPF(ZREAL,ZBUF,1)

!   Wait for input to complete before going on to next field

          IF( NPROC > 1 )THEN
            CALL MPL_BARRIER(CDSTRING='RERESF:')
          ENDIF

          DO JSTGLO=1,NGPTOT,NPROMA
            IBL=(JSTGLO-1)/NPROMA+1
            ISTC=1
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            DO J=ISTC,ICEND
              GMV(J,JLEV,YT0%NDIM+JF,IBL)=ZREAL(J+JSTGLO-1)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

      DO JF=1,YT9%NDIMS

!   Read in gridpoint field and send to processors

        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GMV9S')
          ENDIF
          CALL ISNDGPF(ZBUF,ZREAL)
        ENDIF

!   Receive gridpoint field

        CALL IRCVGPF(ZREAL,ZBUF,1)

!   Wait for input to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPL_BARRIER(CDSTRING='RERESF:')
        ENDIF
        
        DO JSTGLO=1,NGPTOT,NPROMA
          IBL=(JSTGLO-1)/NPROMA+1
          ISTC=1
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          DO J=ISTC,ICEND
            GMVS(J,YT0%NDIMS+JF,IBL)=ZREAL(J+JSTGLO-1)
          ENDDO
        ENDDO
      ENDDO

      DO JF=1,YGFL%NDIM9
        DO JLEV=1,NFLEVG

!   Read in gridpoint field and send to processors

          IF( MYPROC == 1 )THEN
            CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
            IF( IRET < 0 )THEN
              CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFL9')
            ENDIF
            CALL ISNDGPF(ZBUF,ZREAL)
          ENDIF

!   Receive gridpoint field

          CALL IRCVGPF(ZREAL,ZBUF,1)

!   Wait for input to complete before going on to next field

          IF( NPROC > 1 )THEN
            CALL MPL_BARRIER(CDSTRING='RERESF:')
          ENDIF

          DO JSTGLO=1,NGPTOT,NPROMA
            IBL=(JSTGLO-1)/NPROMA+1
            ISTC=1
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            DO J=ISTC,ICEND
              GFL(J,JLEV,YGFL%NDIM0+JF,IBL)=ZREAL(J+JSTGLO-1)
            ENDDO
          ENDDO

        ENDDO
      ENDDO
    ENDIF

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - T9')
      ENDIF
    ENDIF

  ENDIF

!*       4.2   READ SURFACE GRID-POINT DATA

  I = INDEX(CIOSURF,' ')-1

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CLFN=CIOSURF(1:I)//CTIME(1:IT)//CLMYPROC
    CALL PBOPEN(IUNIT,CLFN,'R',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - SURFACE,",&
       & " IRET=",I3," FILE=",A)')IRET,CLFN  
      CALL ABOR1('RERESF: PROBLEM IN PBOPEN - SURFACE')
    ENDIF
  ENDIF

  IF( LFASTRES ) THEN

    DO JBLK=1,NGPBLKS
      CALL PBREAD(IUNIT,ZNPROMABUF,NDIMSURFL*NPROMA*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - SURFACE')
      ENDIF
      CALL GPOPER('PUTALLFLDS',KBL=JBLK,PFIELD=ZNPROMABUF)
    ENDDO

  ELSE

    DO JF=1,NDIMSURFL

!   Read in gridpoint field and send to processors

      IF( MYPROC == 1 )THEN
        CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - SURFACE')
        ENDIF
        CALL ISNDGPF(ZBUF,ZREAL)
      ENDIF

!   Receive gridpoint field

      CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,1)

!   Wait for input to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPL_BARRIER(CDSTRING='RERESF:')
      ENDIF
    ENDDO

    IF (NDIMSURFL > 0) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ISTC=1
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        IBLK=(JSTGLO-1)/NPROMA+1
        DO JF=1,NDIMSURFL
          DO J=ISTC,ICEND
            ZNPROMABUF(J,JF) = ZGPAUX(JSTGLO+J-1,JF)
          ENDDO
        ENDDO
        CALL GPOPER('PUTALLFLDS',KBL=IBLK,PFIELD=ZNPROMABUF)
      ENDDO
    ENDIF
    
  ENDIF

  IF( MYPROC == 1 .OR. LFASTRES )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - SURFACE')
    ENDIF
  ENDIF

!*       4.3   READ UPPER-AIR T GRID-POINT DATA

  IF(YGFL%NUMGPFLDS > 0) THEN
    I = INDEX(CIOGUARF,' ')-1

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CLFN=CIOGUARF(1:I)//CTIME(1:IT)//CLMYPROC
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GPUA,",&
         & " IRET=",I3," FILE=",A)')IRET,CLFN  
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GPUA')
      ENDIF
    ENDIF

    IF(LFASTRES) THEN

      DO JSTGLO=1,NGPTOT,NPROMA
        IBL=(JSTGLO-1)/NPROMA+1
        CALL PBREAD(IUNIT,GFL(1,1,1,IBL),NPROMA*YGFL%NUMGPFLDS*NFLEVG*NREALEN,&
         & IRET)  
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFL T0')
        ENDIF
      ENDDO
    ELSE

      DO JF=1,YGFL%NUMGPFLDS
        DO JLEV=1,NFLEVG

!   Read in gridpoint field and send to processors

          IF( MYPROC == 1 )THEN
            CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
            IF( IRET < 0 )THEN
              CALL ABOR1('RERESF: PROBLEM IN PBREAD - GPUA')
            ENDIF
            CALL ISNDGPF(ZBUF,ZREAL)
          ENDIF

!   Receive gridpoint field

          CALL IRCVGPF(ZREAL,ZBUF,1)

!   Wait for input to complete before going on to next field

          IF( NPROC > 1 )THEN
            CALL MPL_BARRIER(CDSTRING='RERESF:')
          ENDIF

          DO JSTGLO=1,NGPTOT,NPROMA
            IBL=(JSTGLO-1)/NPROMA+1
            ISTC=1
            ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
            IBL=(JSTGLO-1)/NPROMA+1
            DO J=ISTC,ICEND
              GFL(J,JLEV,JF,IBL)=ZREAL(JSTGLO+J-1)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
    ENDIF

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GPUA')
      ENDIF
    ENDIF

    WRITE(NULOUT,'(A)') ' RERESF : STATISTICS FOR ALL G.P. GFL FIELDS'
    DO JGFL=1,YGFL%NUMGPFLDS
      WRITE(NULOUT,'(A)') YGFLC(JGFL)%CNAME
      CALL GPNORM3 (GFL,YGFL%NDIM,JGFL)
    ENDDO
  ENDIF

!*       4.4   READ CUMULATED AND INSTANTANEOUS FLUXES GRID-POINT DATA

  IF (LCUMFU) THEN
    I = INDEX(CIOFURF,' ')-1
  
    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CLFN=CIOFURF(1:I)//CTIME(1:IT)//CLMYPROC
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GFU,",&
         & " IRET=",I3," FILE=",A)')IRET,CLFN  
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GFU')
      ENDIF
    ENDIF

    IF( LFASTRES ) THEN

      IF (NFDCFU > 0) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ISTC=1
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          CALL PBREAD(IUNIT,ZGPAUX,NPROMA*NFDCFU*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFU')
          ENDIF
          CALL SC2WRG (GFUBUF,IPCT,JSTGLO,ISTC,ICEND,ZGPAUX)
        ENDDO
      ENDIF

    ELSE

      DO JF=1,NFDCFU

!   Read in gridpoint field and send to processors

        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFU')
          ENDIF
          CALL ISNDGPF(ZBUF,ZREAL)
        ENDIF

!   Receive gridpoint field
        
        CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,1)

!   Wait for input to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPL_BARRIER(CDSTRING='RERESF:')
        ENDIF
      ENDDO

      IF (NFDCFU > 0) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ISTC=1
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          DO JF=1,NFDCFU
            DO J=ISTC,ICEND
              ZNPROMABUF(J,JF) = ZGPAUX(JSTGLO+J-1,JF)
            ENDDO
          ENDDO
          CALL SC2WRG (GFUBUF,IPCT,JSTGLO,ISTC,ICEND,ZNPROMABUF)
        ENDDO
      ENDIF

    ENDIF

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GFU')
      ENDIF
    ENDIF
  ENDIF

  IF (LXFU) THEN
    I = INDEX(CIOXURF,' ')-1
  
    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CLFN=CIOXURF(1:I)//CTIME(1:IT)//CLMYPROC
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - XFU,",&
         & " IRET=",I3," FILE=",A)')IRET,CLFN  
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - XFU')
      ENDIF
    ENDIF

    IF (LFASTRES) THEN

      IF (NFDXFU > 0) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ISTC=1
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          CALL PBREAD(IUNIT,ZGPAUX,NPROMA*NFDXFU*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - XFU')
          ENDIF
          CALL SC2WRG (XFUBUF,IPCT,JSTGLO,ISTC,ICEND,ZGPAUX)
        ENDDO
      ENDIF

    ELSE

      DO JF=1,NFDXFU

!   Read in gridpoint field and send to processors

        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - XFU')
          ENDIF
          CALL ISNDGPF(ZBUF,ZREAL)
        ENDIF

!   Receive gridpoint field

        CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,1)

!   Wait for input to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPL_BARRIER(CDSTRING='RERESF:')
        ENDIF
      ENDDO

      IF (NFDXFU > 0) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ISTC=1
          ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
          DO JF=1,NFDXFU
            DO J=ISTC,ICEND 
              ZNPROMABUF(J,JF) = ZGPAUX(JSTGLO+J-1,JF)
            ENDDO
          ENDDO
          CALL SC2WRG (XFUBUF,IPCT,JSTGLO,ISTC,ICEND,ZNPROMABUF)
        ENDDO
      ENDIF

    ENDIF

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - XFU')
      ENDIF
    ENDIF

  ENDIF

!*       4.41  READ ADDITIONAL TENDENCIES AND RADIATION FIELD DATA

  IF (LEPHYS) THEN

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      I = INDEX(CIOGXTRARF,' ')-1

      CLFN=CIOGXTRARF(1:I)//CTIME(1:IT)//CLMYPROC
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - XTRA,",&
         & " IRET=",I3," FILE=",A)')IRET,CLFN  
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - XTRA')
      ENDIF
    ENDIF

    IF (LSLPHY) THEN

      IF (LFASTRES) THEN

        CALL PBREAD(IUNIT,SAVTEND,SIZE(SAVTEND)*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - SAVTEND')
        ENDIF
        IF(ALLOCATED(GFLSLP)) THEN
          IF(SIZE(GFLSLP) > 0) THEN
            CALL PBREAD(IUNIT,GFLSLP,SIZE(GFLSLP)*NREALEN,IRET)
            IF( IRET < 0 )THEN
              CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFLSLP')
            ENDIF
          ENDIF
        ENDIF

      ELSE

        DO ILEV=1,NFLEVG
          DO IFLD=1,NVTEND
            IF( MYPROC == 1 )THEN
              CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
              IF( IRET < 0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
              ENDIF
              CALL ISNDGPF(ZBUF,ZREAL)
            ENDIF

            CALL IRCVGPF(ZREAL,ZBUF,1)

            ISTC=1
            DO JBLK=1,NGPBLKS
              IEND=MIN(NPROMA,NGPTOT-ISTC+1)
              DO J=1,IEND
                SAVTEND(J,ILEV,IFLD,JBLK)=ZREAL(J+ISTC-1)
              ENDDO
              ISTC=ISTC+NPROMA
            ENDDO
          ENDDO

          DO IFLD=1,YGFL%NUMFLDSPHY
            IF( MYPROC == 1 )THEN
              CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
              IF( IRET < 0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
              ENDIF
              CALL ISNDGPF(ZBUF,ZREAL)
            ENDIF
            
            CALL IRCVGPF(ZREAL,ZBUF,1)

            ISTC=1
            DO JBLK=1,NGPBLKS
              IEND=MIN(NPROMA,NGPTOT-ISTC+1)
              DO J=1,IEND
                GFLSLP(J,ILEV,IFLD,JBLK)=ZREAL(J+ISTC-1)
              ENDDO
              ISTC=ISTC+NPROMA
            ENDDO
          ENDDO

        ENDDO
      ENDIF
    ENDIF

    IF (LFASTRES) THEN

      CALL PBREAD(IUNIT,EMTD,SIZE(EMTD)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,TRSW,SIZE(TRSW)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,EMTC,SIZE(EMTC)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,TRSC,SIZE(TRSC)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF

      IF (LEPAERO) THEN
        CALL PBREAD(IUNIT,TAUAER,SIZE(TAUAER)*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
        ENDIF
      ENDIF

      CALL PBREAD(IUNIT,SRSWDCS,SIZE(SRSWDCS)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,SRSWD,SIZE(SRSWD)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,EDRO,SIZE(EDRO)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,SRSWPAR,SIZE(SRSWPAR)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,SRSWUVB,SIZE(SRSWUVB)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,SRSWPARC,SIZE(SRSWPARC)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,SRSWTINC,SIZE(SRSWTINC)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF

      CALL PBREAD(IUNIT,RUSTRTI,SIZE(RUSTRTI)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,RVSTRTI,SIZE(RVSTRTI)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,RAHFSTI,SIZE(RAHFSTI)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,REVAPTI,SIZE(REVAPTI)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF
      CALL PBREAD(IUNIT,RTSKTI,SIZE(RTSKTI)*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
      ENDIF

    ELSE

      DO ILEV=1,NFLEVG+1
        DO J=1,4
          IF( MYPROC == 1 )THEN
            CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
            IF( IRET < 0 )THEN
              CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
            ENDIF
            CALL ISNDGPF(ZBUF,ZREAL)
          ENDIF

          CALL IRCVGPF(ZGPAUX(1,J),ZBUF,1)
        ENDDO
 
        ISTC=1
        DO JBLK=1,NGPBLKS
          IEND=MIN(NPROMA,NGPTOT-ISTC+1)
          DO J=1,IEND
            EMTD(J,ILEV,JBLK)=ZGPAUX(J+ISTC-1,1)
            TRSW(J,ILEV,JBLK)=ZGPAUX(J+ISTC-1,2)
            EMTC(J,ILEV,JBLK)=ZGPAUX(J+ISTC-1,3)
            TRSC(J,ILEV,JBLK)=ZGPAUX(J+ISTC-1,4)
            IF (LEPAERO) THEN
              DO JAER=1,6
                TAUAER(J,ILEV,JAER,JBLK)=ZGPAUX(J+ISTC-1,4+JAER)
              ENDDO
            ENDIF
          ENDDO
          ISTC=ISTC+NPROMA
        ENDDO
      ENDDO

      DO J=1,5
        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
          ENDIF
          CALL ISNDGPF(ZBUF,ZREAL)
        ENDIF

        CALL IRCVGPF(ZGPAUX(1,J),ZBUF,1)
      ENDDO
      ISTC=1
      DO JBLK=1,NGPBLKS
        IEND=MIN(NPROMA,NGPTOT-ISTC+1)
        DO J=1,IEND
          SRSWDCS(J,JBLK)=ZGPAUX(J+ISTC-1,1)
          SRSWD  (J,JBLK)=ZGPAUX(J+ISTC-1,2)
          EDRO   (J,JBLK)=ZGPAUX(J+ISTC-1,3)
          SRSWPAR(J,JBLK)=ZGPAUX(J+ISTC-1,4)
          SRSWUVB(J,JBLK)=ZGPAUX(J+ISTC-1,5)
          SRSWPARC(J,JBLK)=ZGPAUX(J+ISTC-1,6)
          SRSWTINC(J,JBLK)=ZGPAUX(J+ISTC-1,7)
        ENDDO
        ISTC=ISTC+NPROMA
      ENDDO

      DO JTILE=1,NTILES

        DO J=1,5
          IF( MYPROC == 1 )THEN
            CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
            IF( IRET < 0 )THEN
              CALL ABOR1('RERESF: PROBLEM IN PBREAD - XTRA')
            ENDIF
            CALL ISNDGPF(ZBUF,ZREAL)
          ENDIF

          CALL IRCVGPF(ZGPAUX(1,J),ZBUF,1)
        ENDDO
        ISTC=1
        DO JBLK=1,NGPBLKS
          IEND=MIN(NPROMA,NGPTOT-ISTC+1)
          DO J=1,IEND
            RUSTRTI(J,JTILE,JBLK)=ZGPAUX(J+ISTC-1,1)
            RVSTRTI(J,JTILE,JBLK)=ZGPAUX(J+ISTC-1,2)
            RAHFSTI(J,JTILE,JBLK)=ZGPAUX(J+ISTC-1,3)
            REVAPTI(J,JTILE,JBLK)=ZGPAUX(J+ISTC-1,4)
            RTSKTI (J,JTILE,JBLK)=ZGPAUX(J+ISTC-1,5)
          ENDDO
          ISTC=ISTC+NPROMA
        ENDDO
      ENDDO
    ENDIF

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - XTRA')
      ENDIF
    ENDIF

  ENDIF

!*       4.5  READ  DDH RESTART DATA

  IF (LSDDH ) THEN 
    I = INDEX(CIODDHRF,' ')-1 

    IF( MYPROC == 1 .OR. LFASTRES )THEN 
      CLFN=CIODDHRF(1:I)//CTIME(1:IT)//CLMYPROC 
      CALL PBOPEN(IUNIT,CLFN,'R',IRET) 
      IF( IRET /= 0 )THEN 
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - DDH,",&
         & " IRET=",I3," FILE=",A)')IRET,CLFN  
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - DDH')
      ENDIF
      CALL PBREAD(IUNIT,IPROCA,NINTLEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - DDH/NPTRW')
      ENDIF
      CALL PBREAD(IUNIT,IPROCB,NINTLEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - DDH/NPTRV')
      ENDIF
      ISDDH=1
      IF( IPROCA /= NPRTRW .OR. IPROCB /= NPRTRV )THEN
        WRITE(NULOUT,'("RERESF: NPRTRW/NPRTRV DIFFERENT ON ",&
         & "DDH RESTART FILE, DDH TURNED OFF")')  
        LSDDH=.FALSE.
        ISDDH=0
      ENDIF

      IF (.NOT.LFASTRES) THEN

        DO JROC=2,NPROC
          ITAG=MTAGDDHRES
          ISND=JROC
          CALL MPL_SEND(ISDDH,KDEST=NPRCIDS(ISND),KTAG=ITAG, &
           & CDSTRING='RERESF:')  
        ENDDO
      ENDIF

    ENDIF

    IF( MYPROC > 1 .AND..NOT.LFASTRES)THEN
      ITAG=MTAGDDHRES
      IRCV=1
      CALL MPL_RECV(ISDDH,KSOURCE=NPRCIDS(IRCV),KTAG=ITAG, &
       & CDSTRING='RERESF:')  
      LSDDH=ISDDH == 1
    ENDIF

    IF( LSDDH )THEN
      CALL DDHRCV(HDCVB0,SIZE(HDCVB0),IUNIT)
      CALL DDHRCV(HDCVB1,SIZE(HDCVB1),IUNIT)
      CALL DDHRCV(HDCS0 ,SIZE(HDCS0 ),IUNIT)
      CALL DDHRCV(HDCS1 ,SIZE(HDCS1 ),IUNIT)
    ENDIF

    IF( MYPROC == 1 .OR. LFASTRES )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - DDH')
      ENDIF
    ENDIF
  ENDIF

!*       4.51 READ DDH DATA FILE and POSITION CORRECTLY AT RESTART TIMESTEP

  IF ( LINC ) THEN
    IINC = NINT( REAL(NSTAR2,JPRB)*TSTEP/3600._JPRB )
  ELSE
    IINC = NSTAR2
  ENDIF
  WRITE (CLNMFI,'(A9,I4.4)') CFNDDH(1:9),IINC
  CLNMFI(4:5)='DL'
  INQUIRE(FILE=CLNMFI(1:9),EXIST=LLEXIST)
  IF (LLEXIST.AND.MYPROC == 1) THEN
!     Rename the DDH data file
    WRITE(CLSHELL,'(''mv '',A,'' '',A)') CLNMFI(1:9),CLNMFI
    CALL SYSTEM(CLSHELL) 
    CALL PBOPEN(IUNITIN,CLNMFI,'r',IRET)
    IF (IRET /= 0) THEN
      WRITE(*,*) ' PROBLEMS OPENING THE DDH DATA FILE',CLNMFI
      WRITE(*,*) ' IRET= ',IRET
      CALL ABOR1('PROBLEMS OPENING THE DDH DATA FILE')
    ENDIF 
    CALL PBOPEN(IUNIT,CLNMFI(1:9),'w',IRET)
    IF (IRET /= 0) THEN
      WRITE(*,*) ' PROBLEMS OPENING THE DDH NEW DATA FILE',CLNMFI(1:9)
      WRITE(*,*) ' IRET= ',IRET
      CALL ABOR1('PROBLEMS OPENING THE DDH NEW DATA FILE')
    ENDIF 
    ALLOCATE(IPSCOD(JPSCOD))
    READ_LOOP:DO
      IRET=0
      CALL PBPSEU(IUNITIN,IPSCOD,NINTLEN*JPSCOD,ILENBYT,IRET)
      if (IRET == -1) THEN
        EXIT READ_LOOP
      ELSEIF(IRET <= -1) THEN
        WRITE(*,*) ' PROBLEMS READING THE DDH DATA FILE',CLNMFI
        WRITE(*,*) ' IRET= ',IRET
        CALL ABOR1('PROBLEMS READING THE DDH DATA FILE')
      ELSE
        ILENPS=JPSCOD
        IBIT=32
        CALL DECOPS2(CLNAME,CLDATA,1,ZDATA,1,IDATA,1,&
         & IBYTE,LLDAT,1,IB1PAR,IPSCOD,ILENPS,&
         & ILENCH,ILENFP,ILENIN,ILENLG,IRSERV,IBIT,IWORD,Iret)  
        IF(IRET /= 0) THEN
          PRINT *,' ERROR IN DECOPS - IERR= ',IRET
          CALL ABOR1('ERROR IN DECOPS FOR DDH DATA FILE')
        ENDIF
        ISTEP=IB1PAR(15)
      ENDIF
      IF (ISTEP < NSTAR2 ) THEN
        CALL PBWRITE(IUNIT,IPSCOD,ILENBYT,IRET)
        IF(IRET < 0) THEN
          WRITE(NULOUT,*)'RERESF: ERROR IN PBWRITE FOR DDH- IERR= ',IRET
          CALL ABOR1('RERESF: ERROR IN PBWRITE FOR DDH')
        ENDIF
      ENDIF
    ENDDO READ_LOOP
    DEALLOCATE(IPSCOD)

    CALL PBCLOSE(IUNITIN,IRET)
    CALL PBCLOSE(IUNIT,IRET)

  ENDIF

!*       4.6 READ ISP DATA

  IF (LMOVPH) THEN
    IF (MYPROC == 1) THEN
      CLFN=TRIM(CIOISPRF)//TRIM(CTIME)
      INQUIRE(NPPPSH,OPENED=LLOPENED)
      IF (.NOT.LLOPENED) THEN
        OPEN(NPPPSH,FORM='UNFORMATTED')
      ENDIF
!     Get the file name
      INQUIRE(NPPPSH,NAME=CLFNISP)
      CLOSE(NPPPSH)
!     Copy the restart file on the local file
      WRITE(CLSHELL,'(A,'' '',A,'' '',A)') TRIM(COPY),TRIM(CLFN),TRIM(CLFNISP)
      CALL SYSTEM(CLSHELL) 
!     Re-open the local file to be ready to go on !!
      OPEN(NPPPSH,FORM='UNFORMATTED',POSITION='APPEND')
    ENDIF
  ENDIF

!     ------------------------------------------------------------------

!*       5.    IF COUPLED WITH WAM CORRECT BEGINNDATE.
!              ---------------------------------------

  IF (LWCOU) THEN
    IWSTEP=NSTAR2-1
    CALL INCDATE(CBEGDAT, (IWSTEP)*NINT(TSTEP))
    NDURAT=REAL(NSTOP-IWSTEP,JPRB)*TSTEP/60._JPRB+0.01_JPRB
  ENDIF

!*       5.1   IF LSTOPH, CORRECT THE RANDOM NUMBERS TO ALLOW
!              FOR THE CALLS MADE IN THE ORIGINAL EXECUTION
!              ----------------------------------------------

  DO ISTEP=0,NSTAR2-1
!     NB:  SURAND2 has already been called once by SURAND1
    IF((LSTOPH.OR.LSTOPH_CASBS.OR.LSTOPH_SPBS) .AND. ISTEP >= 0)  THEN
      CALL SURAND2(ISTEP)
    ENDIF
  ENDDO

!     ------------------------------------------------------------------

ELSE

!*       6.    RESTART CONTROL FILE DOES NOT EXIST
!              -----------------------------------

  LNF = .TRUE.

ENDIF

IF (ALLOCATED(ZGPAUX)) DEALLOCATE (ZGPAUX)
IF (ALLOCATED(ZNPROMABUF)) DEALLOCATE (ZNPROMABUF)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('RERESF',1,ZHOOK_HANDLE)
END SUBROUTINE RERESF
