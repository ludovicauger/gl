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
!        Modified 08-2002 C. Smith : use "w" as prognostic variable in the
!         semi-lag advection of vertical divergence in the NH model.
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT   ,NULRCF   ,NPPPSH
USE YOMCT0   , ONLY : NSTOP    ,NPROC    ,NPRTRW   ,NPRTRV   ,&
            &LNF
USE YOMCT2   , ONLY : NSTAR2
USE YOMDIM   , ONLY : NFLEVG   ,&
            &NPROMA   ,NFGPUA   ,NFLSUR   ,NG2D9    ,NG3D9    ,NG3DH9   ,&
            &NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D     ,LGPUA   ,&
            &LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPOR
USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVSF     ,NVCLIV
USE YOMIOS   , ONLY : CIOSPRF  ,CIOTMRF  ,CIOSURF  ,CIOFURF  ,&
            &CIODDHRF ,CIOXURF  ,CFRCF    ,CIOGUARF,CIOISPRF
USE YOMDYN   , ONLY : TSTEP
USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
USE YOMGPPB  , ONLY : GPPBUF
USE YOMGT9B  , ONLY : GT9BUF
USE YOMRES   , ONLY : CTIME    ,CSTEP
USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
USE YOMGFUB  , ONLY : GFUBUF
USE YOMLDDH  , ONLY : LSDDH
USE YOMMDDH  , ONLY : NDHIDH   ,NDHCS    ,NDHCV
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
USE MPL_MODULE
USE PTRGPD   , ONLY : MVARSF   ,MVCLIV
USE YOMPHY   , ONLY : LSOLV
USE YOMPPC   , ONLY : LMOVPH

IMPLICIT NONE

#include "namrcf.h"
CHARACTER*80 CLFN
CHARACTER*80 CLFNISP
CHARACTER*200 CLSHELL

REAL_B :: ZSP(NSPEC2G)
REAL_B :: ZREAL(NGPTOTMX)
REAL_B :: ZBUF(NGPTOTG)
REAL_B, ALLOCATABLE :: ZGPAUX(:,:),ZNPROMABUF(:,:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: I, ICEND, IFLDT9, ILEN, ILOCLV, IMAXFLDS, IPCT, IPROCA, IPROCB, &
            &IRCV, IRET, ISDDH, ISND, IT, ITAG, IUNIT, IWSTEP, JA, JF, JLEV, &
            &JROC, JSTGLO, JVAR, ISTC, J, IPT

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLEXIST, LLFSTEP,LLOPENED


INTERFACE
#include "emptb.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "gpnorm2.h"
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


        DO JA=1,NPRTRW
          ILEN = NPOSSP(JA+1)-NPOSSP(JA)
          IF( ILEN > 0 )THEN
            CALL SET2PE(ISND,0,0,JA,NBSETLEV(JLEV))
            ITAG = MTAGDISTSP
            IF( NPROC > 1 )THEN
              CALL MPL_SEND(ZSP(NPOSSP(JA):NPOSSP(JA+1)-1), &
               & KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='RERESF:')
            ENDIF
          ENDIF
        ENDDO

      ENDIF

! Receive spectral field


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

! Wait for input to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPL_BARRIER(CDSTRING='RERESF:')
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

      DO JA=1,NPRTRW
        ILEN = NPOSSP(JA+1)-NPOSSP(JA)
        IF( ILEN > 0 )THEN
          CALL SET2PE(ISND,0,0,JA,NBSETSP)
          ITAG = MTAGDISTSP
          IF( NPROC > 1 )THEN
            CALL MPL_SEND(ZSP(NPOSSP(JA):NPOSSP(JA+1)-1), &
             &   KDEST=NPRCIDS(ISND),KTAG=ITAG,CDSTRING='RERESF:')
          ENDIF
        ENDIF
      ENDDO

    ENDIF

! Receive spectral field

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

! Wait for input to complete before going on to next field

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='RERESF:')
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

  IPCT=1
  IMAXFLDS=MAX(NGP,NFGPUA,NFDCFU,NG3D9*NFLEVG+NG3DH9*(NFLEVG+1)+NG2D9)
  ALLOCATE (ZGPAUX(NGPTOT,IMAXFLDS))
  ALLOCATE (ZNPROMABUF(NPROMA,IMAXFLDS))

!*       4.1   READ UPPER-AIR T-DT GRID-POINT DATA

  IF(NSTAR2 > 0) THEN
    LLFSTEP = .FALSE.
  ELSE
    LLFSTEP = .TRUE.
  ENDIF

  IF(.NOT.LLFSTEP) THEN
    IFLDT9  = NG3D9*NFLEVG+NG3DH9*(NFLEVG+1)+NG2D9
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


    DO JF=1,IFLDT9

! Read in gridpoint field and send to processors

      IF( MYPROC == 1 )THEN
        CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - GT9')
        ENDIF
        CALL ISNDGPF(ZBUF,ZREAL)
      ENDIF

! Receive gridpoint field

      CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,1)

! Wait for input to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPL_BARRIER(CDSTRING='RERESF:')
      ENDIF
    ENDDO

    IF (IFLDT9 > 0) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ISTC=1
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        DO JF=1,IFLDT9
          DO J=ISTC,ICEND
            ZNPROMABUF(J,JF) = ZGPAUX(JSTGLO+J-1,JF)
          ENDDO
        ENDDO
        CALL SC2WRG (GT9BUF,IPCT,JSTGLO,ISTC,ICEND,ZNPROMABUF)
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


  DO JF=1,NGP

! Read in gridpoint field and send to processors

    IF( MYPROC == 1 )THEN
      CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
      IF( IRET < 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBREAD - GPP')
      ENDIF
      CALL ISNDGPF(ZBUF,ZREAL)
    ENDIF

! Receive gridpoint field

    CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,1)

! Wait for input to complete before going on to next field

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='RERESF:')
    ENDIF
  ENDDO

  IF (NGP > 0) THEN
    DO JSTGLO=1,NGPTOT,NPROMA
      ISTC=1
      ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
      DO JF=1,NGP
        DO J=ISTC,ICEND
          ZNPROMABUF(J,JF) = ZGPAUX(JSTGLO+J-1,JF)
        ENDDO
      ENDDO
      CALL SC2WRG (GPPBUF,IPCT,JSTGLO,ISTC,ICEND,ZNPROMABUF)
    ENDDO
  ENDIF


  IF( MYPROC == 1 )THEN
    CALL PBCLOSE(IUNIT,IRET)
    IF( IRET /= 0 )THEN
      CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GPP')
    ENDIF
  ENDIF
  WRITE(NULOUT,'(A)') ' RERESF: STATISTICS FOR ALL GPPBUF FIELDS'
  IF (NGPP > 0) THEN
    WRITE(NULOUT,'(A)') ' PROGNOSTIC VARIABLES'
    CALL GPNORM2(NGPP,1,GPPBUF)
  ENDIF
  IF (NVSF > 0) THEN
    WRITE(NULOUT,'(A)') ' VARSF'
    CALL GPNORM2(NVSF,MVARSF,GPPBUF)
  ENDIF
  IF (LSOLV) THEN
    WRITE(NULOUT,'(A)') ' VCLIV'
    CALL GPNORM2(NVCLIV,MVCLIV,GPPBUF)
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


    DO JF=1,NFGPUA

! Read in gridpoint field and send to processors

      IF( MYPROC == 1 )THEN
        CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - GPUA')
        ENDIF
        CALL ISNDGPF(ZBUF,ZREAL)
      ENDIF

! Receive gridpoint field

      CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,1)

! Wait for input to complete before going on to next field

      IF( NPROC > 1 )THEN
        CALL MPL_BARRIER(CDSTRING='RERESF:')
      ENDIF
    ENDDO

    IF (NFGPUA > 0) THEN
      DO JSTGLO=1,NGPTOT,NPROMA
        ISTC=1
        ICEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
        DO JF=1,NFGPUA
          DO J=ISTC,ICEND
            ZNPROMABUF(J,JF) = ZGPAUX(JSTGLO+J-1,JF)
          ENDDO
        ENDDO
        CALL SC2WRG (GPUABUF,IPCT,JSTGLO,ISTC,ICEND,ZNPROMABUF)
       ENDDO
    ENDIF


    IF( MYPROC == 1 )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GPUA')
      ENDIF
    ENDIF

    WRITE(NULOUT,'(A,A)') ' RERESF : STATISTICS FOR ALL ','GPUABUF FIELDS'
    IPT=1
    IF( LGPQ )THEN
      WRITE(NULOUT,'(A)') ' SPECIFIC HUMIDITY '
      CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
      IPT  = IPT +NFLEVG
    ENDIF
    IF( LGPO3 )THEN
      WRITE(NULOUT,'(A)') ' OZONE '
      CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
      IPT  = IPT +NFLEVG
    ENDIF
    IF( LGPL )THEN
      WRITE(NULOUT,'(A)') ' LIQUID WATER '
      CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
      IPT  = IPT +NFLEVG
    ENDIF
    IF( LGPI )THEN
      WRITE(NULOUT,'(A)') ' ICE WATER '
      CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
      IPT  = IPT +NFLEVG
    ENDIF
    IF( LGPA )THEN
      WRITE(NULOUT,'(A)') ' CLOUD FRACTION '
      CALL GPNORM2 (NFLEVG,IPT,GPUABUF)
      IPT  = IPT +NFLEVG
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

    DO JF=1,NFDCFU

! Read in gridpoint field and send to processors

      IF( MYPROC == 1 )THEN
        CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFU')
        ENDIF
        CALL ISNDGPF(ZBUF,ZREAL)
      ENDIF

! Receive gridpoint field
        
      CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,1)

! Wait for input to complete before going on to next field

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

    DO JF=1,NFDXFU

! Read in gridpoint field and send to processors

      IF( MYPROC == 1 )THEN
        CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
        IF( IRET < 0 )THEN
          CALL ABOR1('RERESF: PROBLEM IN PBREAD - XFU')
        ENDIF
        CALL ISNDGPF(ZBUF,ZREAL)
      ENDIF

! Receive gridpoint field

      CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,1)

! Wait for input to complete before going on to next field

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


    IF( MYPROC == 1 )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - XFU')
      ENDIF
    ENDIF

  ENDIF

  IF (ALLOCATED(ZGPAUX)) DEALLOCATE (ZGPAUX)
  IF (ALLOCATED(ZNPROMABUF)) DEALLOCATE (ZNPROMABUF)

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
        ITAG=MTAGDDHRES
        ISND=JROC
        CALL MPL_SEND(ISDDH,KDEST=NPRCIDS(ISND),KTAG=ITAG, &
             &   CDSTRING='RERESF:')
      ENDDO
    ENDIF

    IF( MYPROC > 1 )THEN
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

    IF( MYPROC == 1 )THEN
      CALL PBCLOSE(IUNIT,IRET)
      IF( IRET /= 0 )THEN
        CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - DDH')
      ENDIF
    ENDIF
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
      WRITE(CLSHELL,'(''cp '',A,'' '',A)') TRIM(CLFN),TRIM(CLFNISP)
      CALL SYSTEM(CLSHELL) 
!     Re-open the local file to be ready to go on !!
      OPEN(NPPPSH,FORM='UNFORMATTED')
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
