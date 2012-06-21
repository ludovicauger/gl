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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULRCF
USE YOMCT0   , ONLY : NSTOP    ,NPROC    ,NPRTRW   ,NPRTRV   ,&
            &LNF      ,&
            &LMESSP
USE YOMCT2   , ONLY : NSTAR2
USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,&
            &NPROMA   ,NFGPUA   ,NFLSUR   ,NG2D9    ,NG3D9    ,&
            &NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D     ,LGPUA
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPOR
USE YOMDPHY  , ONLY : NGP
USE YOMIOS   , ONLY : CIOSPRF  ,CIOTMRF  ,CIOSURF  ,CIOFURF  ,&
            &CIODDHRF ,CIOXURF  ,CFRCF    ,CIOGUARF
USE YOMDYN   , ONLY : TSTEP
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMGPPB  , ONLY : GPPBUF
USE YOMGT9B  , ONLY : GT9BUF
USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NLATPBF  ,NSLBR
USE YOMRES   , ONLY : CTIME    ,CSTEP
USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
USE YOMGFUB  , ONLY : GFUBUF
USE YOMLDDH  , ONLY : LSDDH
USE YOMMDDH  , ONLY : NDHIDH   ,NDHTSK   ,NDHCS    ,NDHCV
USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1
USE YOMXFU   , ONLY : NFDXFU   ,LXFU
USE YOMXFUB  , ONLY : XFUBUF
USE YOMGRB   , ONLY : NSTEPLPP
USE YOMGPUAB , ONLY : GPUABUF
USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETV   ,NPTRLL   ,&
            &NBSETLEV ,NBSETSP
USE YOMMPG   , ONLY : NPOSSP
USE YOMMPI   , ONLY : MINTET   ,MREALT
USE YOMTAG   , ONLY : MTAGDISTSP,MTAGDDHRES
USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
USE YOEWCOU  , ONLY : NDURAT   ,LWCOU    ,CBEGDAT
USE YOMMASS  , ONLY : GMASSI   ,GMASS0   ,GMASS9


IMPLICIT NONE

#include "namrcf.h"
REAL_B :: ZGT9(NPROMA,NG3D9*NFLEVG+NG2D9)
REAL_B :: ZGP(NPROMA,NGP)
REAL_B :: ZGPUA(NPROMA,NFGPUA)
REAL_B :: ZCFU(NPROMA,NFDCFU)
REAL_B :: ZXFU(NPROMA,NFDXFU)
CHARACTER*80 CLFN

REAL_B :: ZSP(NSPEC2G)
REAL_B :: ZREAL(NGPTOTMX)
REAL_B :: ZBUF(NGPTOTG)
REAL_B, ALLOCATABLE :: ZGPAUX(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, IB, IBUFLEN, ICEND, IEND, IENDROW, IERR,&
             &IFLDT9, II, ILEN, ILENB, ILENR, ILOCLV, ILRECV, &
             &IMAXFLDS, IMAXRECS, INUMB, IPCT, IPROCA, &
             &IPROCB, IRCV, IRCVID, IRCVTG, IREADS, IREC, &
             &IRET, ISDDH, ISENDER, ISND, IST, ISTA, ISTROW, &
             &IT, ITAG, ITAGR, IUNIT, IUSERS, IWRDS, IWSTEP, &
             &IZBUFF, IZDUM, JA, JF, JJPCT, JLAT, JLEV, &
             &JNM, JROC, JSTGLO, JVAR

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEXIST, LLFSTEP


INTERFACE
#include "emptb.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
END INTERFACE

!     ------------------------------------------------------------------

!*       1.    READ  RESTART CONTROL FILE
!              --------------------------


INQUIRE(FILE=CFRCF,EXIST=LLEXIST)

IF (LLEXIST) THEN

  LNF = .FALSE.
  OPEN  (NULRCF,FILE=CFRCF,DELIM="QUOTE")
  READ  (NULRCF,NAMRCF)
  CLOSE (NULRCF,STATUS='KEEP')

!        1.1   MODIFY CONTROL VARIABLES FROM CONTENTS OF RCF

  READ(CSTEP,'(I8)') NSTAR2
  WRITE(NULOUT,'(A,I5.5)') ' READING RESTART FILES - STEP=',NSTAR2
  IT=INDEX(CTIME,' ')-1

!    ------------------------------------------------------------------

!*       3.    READ  SPECTRAL DATA
!              -------------------

  IMAXRECS = 2
  IUSERS   = 1
  I = INDEX(CIOSPRF,' ')-1

  IF( MYPROC == 1 )THEN
    CLFN=CIOSPRF(1:I)//CTIME(1:IT)
    CALL PBOPEN(IUNIT,CLFN,'R',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - SPA,",&
       &" IRET=",I3," FILE=",A)')IRET,CLFN
      CALL ABOR1('RERESF: PROBLEM IN PBOPEN - SPA')
    ENDIF
  ENDIF


! Read in SPA3, a field at a time......................

  DO JVAR=1,NS3D
    DO JLEV=1,NFLEVG

! Read in spectral field

      IF( MYPROC == 1 )THEN
        CALL PBREAD(IUNIT,ZSP,NSPEC2G*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - SPA3')
        ENDIF

! Send spectral field to processors

        IF(LMESSP) THEN

          DO JA=1,NPRTRW
            ILEN = NPOSSP(JA+1)-NPOSSP(JA)
            IF( ILEN > 0 )THEN
              CALL SET2PE(ISND,0,0,JA,NBSETLEV(JLEV))
              ITAG = MTAGDISTSP+((JVAR-1)*NFLEVG+JLEV)*NPROC+ISND
              IF( NPROC > 1 )THEN
                CALL MPE_SEND(ZSP(NPOSSP(JA)),ILEN,MREALT,&
                 &NPRCIDS(ISND),ITAG,0,0,0,IERR)
                IF( IERR < 0 )THEN
                  CALL ABOR1('RERESF: ERROR IN MPE_SEND - SPA3')
                ENDIF
              ENDIF
            ENDIF
          ENDDO

        ENDIF

      ENDIF

! Receive spectral field


      IF( NBSETLEV(JLEV) == MYSETV )THEN
        IF( NSPEC2 > 0 )THEN
          IRCV=1
          ITAG=MTAGDISTSP+((JVAR-1)*NFLEVG+JLEV)*NPROC+MYPROC
          IF( NPROC > 1 )THEN
            CALL MPE_RECV(ZSP,NSPEC2,MREALT,&
             &NPRCIDS(IRCV),ITAG,0,0,&
             &0,ILENR,ISENDER,ITAGR,IERR)
            IF( IERR < 0 )THEN
              CALL ABOR1('RERESF: ERROR IN MPE_RECV - SPA3')
            ENDIF
          ENDIF
          ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
          SPA3(ILOCLV,1:NSPEC2,JVAR)=ZSP(1:NSPEC2)
        ENDIF
      ENDIF

! Wait for input to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR /= 0 )THEN
          CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - SPA3')
        ENDIF
      ENDIF
    ENDDO
  ENDDO


! Read in SPA2, a field at a time......................

  DO JVAR=1,NS2D
      
! Read in spectral field

    IF( MYPROC == 1 )THEN
      CALL PBREAD(IUNIT,ZSP,NSPEC2G*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - SPA2')
      ENDIF

! Send spectral field to processors

      IF(LMESSP) THEN

        DO JA=1,NPRTRW
          ILEN = NPOSSP(JA+1)-NPOSSP(JA)
          IF( ILEN > 0 )THEN
            CALL SET2PE(ISND,0,0,JA,NBSETSP)
            ITAG = MTAGDISTSP+(JVAR-1)*NPROC+ISND
            IF( NPROC > 1 )THEN
              CALL MPE_SEND(ZSP(NPOSSP(JA)),ILEN,MREALT,&
               &NPRCIDS(ISND),ITAG,0,0,0,IERR)
              IF( IERR < 0 )THEN
                CALL ABOR1('RERESF: ERROR IN MPE_SEND - SPA2')
              ENDIF
            ENDIF
          ENDIF
        ENDDO
        
      ENDIF

    ENDIF

! Receive spectral field

    IF( NBSETSP == MYSETV )THEN
      IF( NSPEC2 > 0 )THEN
        IRCV=1
        ITAG=MTAGDISTSP+(JVAR-1)*NPROC+MYPROC
        IF( NPROC > 1 )THEN
          CALL MPE_RECV(ZSP,NSPEC2,MREALT,&
           &NPRCIDS(IRCV),ITAG,0,0,&
           &0,ILENR,ISENDER,ITAGR,IERR)
          IF( IERR < 0 )THEN
            CALL ABOR1('RERESF: ERROR IN MPE_RECV - SPA2')
          ENDIF
        ENDIF
        SPA2(1:NSPEC2,JVAR)=ZSP(1:NSPEC2)
      ENDIF
    ENDIF

! Wait for input to complete before going on to next field

    IF( NPROC > 1 )THEN
      CALL MPE_BARRIER(IERR)
      IF( IERR /= 0 )THEN
        CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - SPA2')
      ENDIF
    ENDIF
  ENDDO

  IF( MYPROC == 1 )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - SPA')
    ENDIF
  ENDIF


!        3.1   COMPUTE OROGRAPHY IN GRID SPACE

  CALL SUOROG(SPOR,.FALSE.)

!     ------------------------------------------------------------------

!*       4.    READ UPPER-AIR AND SURFACE DATA
!              -------------------------------

  IF (LMESSP) THEN
    IPCT=1
    IMAXFLDS=MAX(NGP,NFGPUA,NFDCFU,NG3D9*NFLEVG+NG2D9)
    ALLOCATE (ZGPAUX(NGPTOT,IMAXFLDS))
  ENDIF

!*       4.1   READ UPPER-AIR T-DT GRID-POINT DATA

  IF(NSTAR2 > 0) THEN
    LLFSTEP = .FALSE.
  ELSE
    LLFSTEP = .TRUE.
  ENDIF

  IF(.NOT.LLFSTEP) THEN
    IFLDT9  = NG3D9*NFLEVG+NG2D9
    IMAXRECS = NDGEN-NDGSA+1
    I = INDEX(CIOTMRF,' ')-1

    IF( MYPROC == 1 )THEN
      CLFN=CIOTMRF(1:I)//CTIME(1:IT)
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GT9,",&
         &" IRET=",I3," FILE=",A)')IRET,CLFN
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GT9')
      ENDIF
    ENDIF

    IF(LMESSP) THEN

      DO JF=1,IFLDT9

! Read in gridpoint field and send to processors

        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GT9')
          ENDIF
          CALL ISNDGPF(ZBUF,ZREAL,JF,0)
        ENDIF

! Receive gridpoint field

        CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR /= 0 )THEN
            CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - GT9')
          ENDIF
        ENDIF
      ENDDO

      IF (IFLDT9 > 0) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
          CALL SC2WRG (GT9BUF,IPCT,JSTGLO,JSTGLO,ICEND,ZGPAUX)
        ENDDO
      ENDIF

    ELSE
!              LMESSP=false
      DO JJPCT=NDGSA,NSLBR
        IF (NSLBCT(3,JJPCT)  ==  1) THEN
          ISTROW  = MAX(1,NSLBCT(1,JJPCT))
          IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
          IST     = NCIST (ISTROW )
          IEND    = NCIEND(IENDROW)
          IPCT    = JJPCT
          ILEN=IFLDT9*NPROMA*NREALEN
          CALL PBREAD(IUNIT,ZGT9,ILEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GT9')
          ENDIF
          
          CALL SC2WRG(GT9BUF,IPCT,1,IST,IEND,ZGT9)
        ENDIF

      ENDDO

    ENDIF

    IF( MYPROC == 1 )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GT9')
      ENDIF
    ENDIF

  ENDIF

!*       4.2   READ SURFACE GRID-POINT DATA

  IMAXRECS = NDGEN-NDGSA+1
  I = INDEX(CIOSURF,' ')-1

  IF( MYPROC == 1 )THEN
    CLFN=CIOSURF(1:I)//CTIME(1:IT)
    CALL PBOPEN(IUNIT,CLFN,'R',IRET)
    IF( IRET /= 0 )THEN
      WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GPP,",&
       &" IRET=",I3," FILE=",A)')IRET,CLFN
      CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GPP')
    ENDIF
  ENDIF

  IF(LMESSP) THEN

    DO JF=1,NGP

! Read in gridpoint field and send to processors

      IF( MYPROC == 1 )THEN
        CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - GPP')
        ENDIF
        CALL ISNDGPF(ZBUF,ZREAL,JF,0)
      ENDIF

! Receive gridpoint field

      CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPE_BARRIER(IERR)
        IF( IERR /= 0 )THEN
          CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - GPP')
        ENDIF
      ENDIF
    ENDDO

    IF (NGP > 0) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
        CALL SC2WRG(GPPBUF,IPCT,JSTGLO,JSTGLO,ICEND,ZGPAUX)
      ENDDO
    ENDIF

  ELSE
!            LMESSP=false

    DO JLAT=NDGSA,NSLBR
      IF (NSLBCT(3,JLAT)  ==  1) THEN
        ISTROW=MAX(1,NSLBCT(1,JLAT))
        IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
        IPCT = NLATPBF(ISTROW)
        IST  = NCIST(ISTROW)
        IEND = NCIEND(IENDROW)
        ILEN=NGP*NPROMA*NREALEN
        CALL PBREAD(IUNIT,ZGP,ILEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('WRRESF: PROBLEM IN PBREAD - GPP')
        ENDIF
        
        CALL SC2WRG(GPPBUF,IPCT,1,IST,IEND,ZGP)
      ENDIF

    ENDDO
    
  ENDIF

  IF( MYPROC == 1 )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GPP')
    ENDIF
  ENDIF


!*       4.3   READ UPPER-AIR T GRID-POINT DATA

  IF(LGPUA) THEN
    I = INDEX(CIOGUARF,' ')-1

    IF( MYPROC == 1 )THEN
      CLFN=CIOGUARF(1:I)//CTIME(1:IT)
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GPUA,",&
         &" IRET=",I3," FILE=",A)')IRET,CLFN
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GPUA')
      ENDIF
    ENDIF

    IF(LMESSP) THEN

      DO JF=1,NFGPUA

! Read in gridpoint field and send to processors

        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GPUA')
          ENDIF
          CALL ISNDGPF(ZBUF,ZREAL,JF,0)
        ENDIF

! Receive gridpoint field

        CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR /= 0 )THEN
            CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - GPUA')
          ENDIF
        ENDIF
      ENDDO

      IF (NFGPUA > 0) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
          CALL SC2WRG(GPUABUF,IPCT,JSTGLO,JSTGLO,ICEND,ZGPAUX)
        ENDDO
      ENDIF

    ELSE
!             LMESSP=false
      DO JLAT=NDGSA,NSLBR

        IF(NSLBCT(3,JLAT) == 1) THEN
          ISTROW=MAX(1,NSLBCT(1,JLAT))
          IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
          IPCT = NLATPBF(ISTROW)
          IST  = NCIST(ISTROW)
          IEND = NCIEND(IENDROW)
          ILEN=NFGPUA*NPROMA*NREALEN
          CALL PBREAD(IUNIT,ZGPUA,ILEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBREAD - GPUA')
          ENDIF

          CALL SC2WRG(GPUABUF,IPCT,1,IST,IEND,ZGPUA)
        ENDIF
        
      ENDDO

    ENDIF

    IF( MYPROC == 1 )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GPUA')
      ENDIF
    ENDIF

  ENDIF

!*       4.4   READ CUMULATED AND INSTANTANEOUS FLUXES GRID-POINT DATA

  IF (LCUMFU) THEN
    I = INDEX(CIOFURF,' ')-1
  
    IF( MYPROC == 1 )THEN
      CLFN=CIOFURF(1:I)//CTIME(1:IT)
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GFU,",&
         &" IRET=",I3," FILE=",A)')IRET,CLFN
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GFU')
      ENDIF
    ENDIF

    IF(LMESSP) THEN

      DO JF=1,NFDCFU

! Read in gridpoint field and send to processors

        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFU')
          ENDIF
          CALL ISNDGPF(ZBUF,ZREAL,JF,0)
        ENDIF

! Receive gridpoint field
        
        CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR /= 0 )THEN
            CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - GFU')
          ENDIF
        ENDIF
      ENDDO

      IF (NFDCFU > 0) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
          CALL SC2WRG(GFUBUF,IPCT,JSTGLO,JSTGLO,ICEND,ZGPAUX)
        ENDDO
      ENDIF

    ELSE
!            LMESSP=false

      DO JLAT=NDGSA,NSLBR

        IF(NSLBCT(3,JLAT) == 1) THEN
          ISTROW=MAX(1,NSLBCT(1,JLAT))
          IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
          IPCT = NLATPBF(ISTROW)
          IST  = NCIST(ISTROW)
          IEND = NCIEND(IENDROW)
          ILEN=NFDCFU*NPROMA*NREALEN
          CALL PBREAD(IUNIT,ZCFU,ILEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBREAD - GFU')
          ENDIF

          CALL SC2WRG(GFUBUF,IPCT,1,IST,IEND,ZCFU)
        ENDIF

      ENDDO

    ENDIF

    IF( MYPROC == 1 )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GFU')
      ENDIF
    ENDIF
  ENDIF

  IF (LXFU) THEN
    I = INDEX(CIOXURF,' ')-1
  
    IF( MYPROC == 1 )THEN
      CLFN=CIOXURF(1:I)//CTIME(1:IT)
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - XFU,",&
         &" IRET=",I3," FILE=",A)')IRET,CLFN
        CALL ABOR1('RERESF: PROBLEM IN PBOPEN - XFU')
      ENDIF
    ENDIF

    IF(LMESSP) THEN

      DO JF=1,NFDXFU

! Read in gridpoint field and send to processors

        IF( MYPROC == 1 )THEN
          CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('RERESF: PROBLEM IN PBREAD - XFU')
          ENDIF
          CALL ISNDGPF(ZBUF,ZREAL,JF,0)
        ENDIF

! Receive gridpoint field

        CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

        IF( NPROC > 1 )THEN
          CALL MPE_BARRIER(IERR)
          IF( IERR /= 0 )THEN
            CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - XFU')
          ENDIF
        ENDIF
      ENDDO

      IF (NFDXFU > 0) THEN
        DO JSTGLO=1,NGPTOT,NPROMA
          ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
          CALL SC2WRG(XFUBUF,IPCT,JSTGLO,JSTGLO,ICEND,ZGPAUX)
        ENDDO
      ENDIF

    ELSE
!             LMESSP=false 

      DO JLAT=NDGSA,NSLBR

        IF(NSLBCT(3,JLAT) == 1) THEN
          ISTROW=MAX(1,NSLBCT(1,JLAT))
          IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
          IPCT = NLATPBF(ISTROW)
          IST  = NCIST(ISTROW)
          IEND = NCIEND(IENDROW)
          ILEN=NFDXFU*NPROMA*NREALEN
          CALL PBREAD (IUNIT,ZXFU,ILEN,IRET)
          IF( IRET < 0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBREAD  - XFU')
          ENDIF

          CALL SC2WRG(XFUBUF,IPCT,1,IST,IEND,ZXFU)
        ENDIF

      ENDDO

    ENDIF

    IF( MYPROC == 1 )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - XFU')
      ENDIF
    ENDIF

  ENDIF

  IF (LMESSP) THEN
    IF (ALLOCATED(ZGPAUX)) DEALLOCATE (ZGPAUX)
  ENDIF

!*       4.5  READ  DDH DATA

  IF (LSDDH ) THEN
    I = INDEX(CIODDHRF,' ')-1

    IF( MYPROC == 1 )THEN
      CLFN=CIODDHRF(1:I)//CTIME(1:IT)
      CALL PBOPEN(IUNIT,CLFN,'R',IRET)
      IF( IRET /= 0 )THEN
        WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - DDH,",&
           &" IRET=",I3," FILE=",A)')IRET,CLFN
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
         &"DDH RESTART FILE, DDH TURNED OFF")')
        LSDDH=.FALSE.
        ISDDH=0
      ENDIF
      DO JROC=2,NPROC
        ITAG=MTAGDDHRES+JROC*10+1
        ISND=JROC
        ILEN=1
        CALL MPE_SEND(ISDDH,ILEN,MINTET,NPRCIDS(ISND),ITAG,0,0,0,IERR)
        IF( IERR < 0 )THEN
          CALL ABOR1('RERESF: ERROR SENDING ISDDH')
        ENDIF
      ENDDO
    ENDIF

    IF( MYPROC > 1 )THEN
      ITAG=MTAGDDHRES+MYPROC*10+1
      IRCV=1
      ILEN=1
      CALL MPE_RECV(ISDDH,ILEN,MINTET,NPRCIDS(IRCV),&
       &ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
      IF( IERR < 0 )THEN
        CALL ABOR1('RERESF: ERROR RECEIVING ISDDH')
      ENDIF
      LSDDH=ISDDH == 1
    ENDIF

    IF( LSDDH )THEN
      CALL DDHRCV(HDCVB0,SIZE(HDCVB0),IUNIT)
      CALL DDHRCV(HDCVB1,SIZE(HDCVB1),IUNIT)
      CALL DDHRCV(HDCS0 ,SIZE(HDCS0 ),IUNIT)
      CALL DDHRCV(HDCS1 ,SIZE(HDCS1 ),IUNIT)
    ENDIF

    IF( MYPROC == 1 )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - DDH')
      ENDIF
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

!     ------------------------------------------------------------------

ELSE

!*       6.    RESTART CONTROL FILE DOES NOT EXIST
!              -----------------------------------

  LNF = .TRUE.

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE RERESF


