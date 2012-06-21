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
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULRCF
      USE YOMCT0   , ONLY : NSTOP    ,NPROC    ,NPROCA   ,NPROCB   ,
     &            LCRAYPVP ,LNF      ,LIOTMDT  ,LIOGPP   ,LIOCFU   ,
     &            LIOXFU   ,LIOGPUA  ,LRPOLE   ,LMESSP
      USE YOMCT2   , ONLY : NSTAR2
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEVG   ,
     &            NPROMA   ,NFGPUA   ,NFLSUR   ,NG2D9    ,NG3D9    ,
     &            NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D     ,LGPUA
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPOR
      USE YOMDPHY  , ONLY : NGP
      USE YOMIOS   , ONLY : CIOSPRF  ,CIOTMRF  ,CIOSURF  ,CIOFURF  ,
     &            CIODDHRF ,CIOXURF  ,CFRCF    ,CIOGUARF ,LTRACEIO ,
     &            NIOTMDT  ,NBLIOT9  ,NIOBFT9  ,NPCKFT9  ,NEXPBT9  ,
     &            NIOGPUA  ,NPCKFGU  ,NEXPBGU  ,NIOGPP   ,NBLIOGP  ,
     &            NIOBFGP  ,NPCKFGP  ,NEXPBGP  ,NIOCFU   ,NBLIOCF  ,
     &            NIOBFCF  ,NPCKFCF  ,NEXPBCF  ,NIOXFU   ,NBLIOXF  ,
     &            NIOBFXF  ,NPCKFXF  ,NEXPBXF  ,NIOSPRF  ,NIOTMRF  ,
     &            NIOSURF  ,NIOFURF  ,NIODDHRF ,NIOXURF  ,NIOGUARF
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMGT9B  , ONLY : NLENGT9B ,GT9BUF   ,NSTAGT9B
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NLATPBF  ,
     &            NSLBR
      USE YOMRES   , ONLY : CTIME    ,CSTEP
      USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE YOMLDDH  , ONLY : LSDDH
      USE YOMMDDH  , ONLY : NDHIDH   ,NDHTSK   ,NDHCS    ,NDHCV
      USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1
      USE YOMXFU   , ONLY : NFDXFU   ,LXFU
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE YOMGRB   , ONLY : NSTEPLPP
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETB   ,NPTRLL   ,
     &            NBSETLEV ,NBSETSP
      USE YOMMPG   , ONLY : NPOSSP
      USE YOMMPI   , ONLY : MINTET   ,MREALT
      USE YOMTAG   , ONLY : MTAGDISTSP,MTAGDDHRES
      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOEWCOU  , ONLY : NDURAT   ,LWCOU    ,CBEGDAT
      USE YOMMASS  , ONLY : GMASSI   ,GMASS0   ,GMASS9

      IMPLICIT LOGICAL(L)
#include "namrcf.h"
      REAL ZDDHBUF(((2*NDHIDH*NDHTSK*((NFLEVG+1)*NDHCV+NDHCS)+511)
     &             /512+1)*512)
      REAL ZSPA3B(((NFLSUR*NSPEC2*NS3D-1)/512+1)*512)
      REAL ZSPA2B(((       NSPEC2*NS2D-1)/512+1)*512)
      REAL ZGT9(NPROMA,NG3D9*NFLEVG+NG2D9)
      REAL ZGP(NPROMA,NGP)
      REAL ZGPUA(NPROMA,NFGPUA) 
      REAL ZCFU(NPROMA,NFDCFU) 
      REAL ZXFU(NPROMA,NFDXFU) 
      CHARACTER*80 CLFN

      REAL ZSP(NSPEC2G)
      REAL ZREAL(NGPTOTMX)
      REAL ZBUF(NGPTOTG)
      REAL, ALLOCATABLE :: ZGPAUX(:,:)
      INTEGER LOC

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
        WRITE(NULOUT,'(A,I5.5)') ' READING RESTART FILES - STEP=',
     &   NSTAR2
        IT=INDEX(CTIME,' ')-1

!     ------------------------------------------------------------------

!*       2.    PREPARE WORK FILES
!              -------------------


!        2.1   PREPARE WORK FILES

        IF(LIOTMDT) THEN
          IMAXRECS = NDGEN-NDGSA+1
          IREADS   = 0
          CALL MIOBUFR(NIOTMDT,NIOBFT9,IZDUM,IZDUM,NBLIOT9)
          CALL MIOSREC(NIOTMDT,IREADS,0,IMAXRECS,0,0)
        ENDIF

        IF(LIOGPP) THEN
          IMAXRECS = NDGEN-NDGSA+1
          IREADS   = 0
          CALL MIOBUFR(NIOGPP,NIOBFGP,IZDUM,IZDUM,NBLIOGP)
          CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
        ENDIF

        IF(LGPUA.AND.LIOGPUA) THEN
          IMAXRECS = NDGEN-NDGSA+1
          IREADS   = 0
          CALL MIOBUFR(NIOGPUA,1,IZDUM,IZDUM,1)
          CALL MIOSREC(NIOGPUA,IREADS,0,IMAXRECS,0,0)
        ENDIF

        IF(LCUMFU.AND.LIOCFU) THEN
          IMAXRECS = NDGEN-NDGSA+1
          IREADS   = 0
          CALL MIOBUFR(NIOCFU,NIOBFCF,IZDUM,IZDUM,NBLIOCF)
          CALL MIOSREC(NIOCFU,IREADS,0,IMAXRECS,0,0)
        ENDIF

        IF(LXFU.AND.LIOXFU) THEN
          IMAXRECS = NDGEN-NDGSA+1
          IREADS   = 0
          CALL MIOBUFR(NIOXFU,NIOBFXF,IZDUM,IZDUM,NBLIOXF)
          CALL MIOSREC(NIOXFU,IREADS,0,IMAXRECS,0,0)
        ENDIF

!     ------------------------------------------------------------------

!*       3.    READ  SPECTRAL DATA
!              -------------------

        IMAXRECS = 2
        IUSERS   = 1
        I = INDEX(CIOSPRF,' ')-1
        IF (.NOT.LCRAYPVP) THEN

          IF( MYPROC.EQ.1 )THEN
            CLFN=CIOSPRF(1:I)//CTIME(1:IT)
            CALL PBOPEN(IUNIT,CLFN,'R',IRET)
            IF( IRET.NE.0 )THEN
              WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - SPA,",
     &          " IRET=",I3," FILE=",A)')IRET,CLFN
              CALL ABOR1('RERESF: PROBLEM IN PBOPEN - SPA')
            ENDIF
          ENDIF


! Read in SPA3, a field at a time......................

          DO JVAR=1,NS3D
            DO JLEV=1,NFLEVG

! Read in spectral field

              IF( MYPROC.EQ.1 )THEN
                CALL PBREAD(IUNIT,ZSP,NSPEC2G*NREALEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('RERESF: PROBLEM IN PBREAD - SPA3')
                ENDIF

! Send spectral field to processors

                IF(LMESSP) THEN

                  DO JA=1,NPROCA
                    ILEN = NPOSSP(JA+1)-NPOSSP(JA)
                    IF( ILEN.GT.0 )THEN
                      ISND = (NBSETLEV(JLEV)-1) * NPROCA + JA
                      ITAG = MTAGDISTSP+((JVAR-1)*NFLEVG+JLEV)*NPROC+
     &                 ISND
                      IF( NPROC.GT.1 )THEN
                        CALL MPE_SEND(ZSP(NPOSSP(JA)),ILEN,MREALT,
     &                   NPRCIDS(ISND),ITAG,0,0,0,IERR)
                        IF( IERR.LT.0 )THEN
                          CALL ABOR1('RERESF: ERROR IN MPE_SEND - SPA3')
                        ENDIF
                      ENDIF
                    ENDIF
                  ENDDO

                ENDIF

              ENDIF

! Receive spectral field

              IF( NBSETLEV(JLEV).EQ.MYSETB )THEN
                IF( NSPEC2.GT.0 )THEN
                  IRCV=1
                  ITAG=MTAGDISTSP+((JVAR-1)*NFLEVG+JLEV)*NPROC+MYPROC
                  IF( NPROC.GT.1 )THEN
                    CALL MPE_RECV(ZSP,NSPEC2,MREALT,
     &                            NPRCIDS(IRCV),ITAG,0,0,
     &                            0,ILENR,ISENDER,ITAGR,IERR)
                    IF( IERR.LT.0 )THEN
                      CALL ABOR1('RERESF: ERROR IN MPE_RECV - SPA3')
                    ENDIF
                  ENDIF
                  ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
                  SPA3(ILOCLV,1:NSPEC2,JVAR)=ZSP(1:NSPEC2)
                ENDIF
              ENDIF

! Wait for input to complete before going on to next field

              IF( NPROC.GT.1 )THEN
                CALL MPE_BARRIER(IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - SPA3')
                ENDIF
              ENDIF
            ENDDO
          ENDDO


! Read in SPA2, a field at a time......................

          DO JVAR=1,NS2D

! Read in spectral field

            IF( MYPROC.EQ.1 )THEN
              CALL PBREAD(IUNIT,ZSP,NSPEC2G*NREALEN,IRET)
              IF( IRET.LT.0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBREAD - SPA2')
              ENDIF

! Send spectral field to processors

              IF(LMESSP) THEN

                DO JA=1,NPROCA
                  ILEN = NPOSSP(JA+1)-NPOSSP(JA)
                  IF( ILEN.GT.0 )THEN
                    ISND = (NBSETSP-1) * NPROCA + JA
                    ITAG = MTAGDISTSP+(JVAR-1)*NPROC+ISND
                    IF( NPROC.GT.1 )THEN
                      CALL MPE_SEND(ZSP(NPOSSP(JA)),ILEN,MREALT,
     &                 NPRCIDS(ISND),ITAG,0,0,0,IERR)
                      IF( IERR.LT.0 )THEN
                        CALL ABOR1('RERESF: ERROR IN MPE_SEND - SPA2')
                      ENDIF
                    ENDIF
                  ENDIF
                ENDDO

              ENDIF

            ENDIF

! Receive spectral field

            IF( NBSETSP.EQ.MYSETB )THEN
              IF( NSPEC2.GT.0 )THEN
                IRCV=1
                ITAG=MTAGDISTSP+(JVAR-1)*NPROC+MYPROC
                IF( NPROC.GT.1 )THEN
                  CALL MPE_RECV(ZSP,NSPEC2,MREALT,
     &                          NPRCIDS(IRCV),ITAG,0,0,
     &                          0,ILENR,ISENDER,ITAGR,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1('RERESF: ERROR IN MPE_RECV - SPA2')
                  ENDIF
                ENDIF
                SPA2(1:NSPEC2,JVAR)=ZSP(1:NSPEC2)
              ENDIF
            ENDIF

! Wait for input to complete before going on to next field

            IF( NPROC.GT.1 )THEN
              CALL MPE_BARRIER(IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - SPA2')
              ENDIF
            ENDIF
          ENDDO

          IF( MYPROC.EQ.1 )THEN
            CALL PBCLOSE(IUNIT,IRET)
            IF( IRET.NE.0 )THEN
              CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - SPA')
            ENDIF
          ENDIF

        ELSE

          CALL MIOOPEN(CIOSPRF(1:I)//CTIME,NIOSPRF,'RAW',
     &     IMAXRECS,IUSERS,LTRACEIO,.TRUE.)
          INUMB   = 1
          IZBUFF  = 0
          IBUFLEN = 0
          CALL MIOBUFR(NIOSPRF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
          CALL MIOSREC(NIOSPRF,-1,0,IMAXRECS,0,0)

          IREC = 1
          IB   = LOC(ZSPA3B)
          ILEN = 0
          CALL MIOREAD (NIOSPRF,IREC,ILEN,IB,'WAIT')
          IREC = 2
          IB   = LOC(ZSPA2B)
          ILEN = 0
          CALL MIOREAD (NIOSPRF,IREC,ILEN,IB,'WAIT')

          II=0         
          DO JVAR=1,NS3D
            DO JNM=1,NSPEC2
              DO JLEV=1,NFLSUR
                II=II+1
                SPA3(JLEV,JNM,JVAR)=ZSPA3B(II)
              ENDDO
            ENDDO
          ENDDO      

          II=0         
          DO JVAR=1,NS2D
            DO JNM=1,NSPEC2
              II=II+1
              SPA2(JNM,JVAR)=ZSPA2B(II)
            ENDDO
          ENDDO      

          CALL MIOCLOSE(NIOSPRF,'KEEP')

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

        IF(NSTAR2.GT.0) THEN
          LLFSTEP = .FALSE.
        ELSE
          LLFSTEP = .TRUE.
        ENDIF

        IF(.NOT.LLFSTEP) THEN
          IFLDT9  = NG3D9*NFLEVG+NG2D9
          IMAXRECS = NDGEN-NDGSA+1
          I = INDEX(CIOTMRF,' ')-1
          IF (.NOT.LCRAYPVP) THEN

            IF( MYPROC.EQ.1 )THEN
              CLFN=CIOTMRF(1:I)//CTIME(1:IT)
              CALL PBOPEN(IUNIT,CLFN,'R',IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GT9,",
     &            " IRET=",I3," FILE=",A)')IRET,CLFN
                CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GT9')
              ENDIF
            ENDIF

            IF(LMESSP) THEN

              DO JF=1,IFLDT9

! Read in gridpoint field and send to processors

                IF( MYPROC.EQ.1 )THEN
                  CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
                  IF( IRET.LT.0 )THEN
                    CALL ABOR1('RERESF: PROBLEM IN PBREAD - GT9')
                  ENDIF
                  CALL ISNDGPF(ZBUF,ZREAL,JF,0)
                ENDIF

! Receive gridpoint field

                CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

                IF( NPROC.GT.1 )THEN
                  CALL MPE_BARRIER(IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - GT9')
                  ENDIF
                ENDIF
              ENDDO

              IF (IFLDT9.GT.0) THEN
                DO JSTGLO=1,NGPTOT,NPROMA
                  ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
                  CALL SC2WRG(NGPTOT,IPCT,IFLDT9,NIOTMDT,NDGSA,
     &             GT9BUF,NLENGT9B,NSTAGT9B(IPCT),JSTGLO,LIOTMDT,
     &             JSTGLO,ICEND,NPCKFT9,NEXPBT9,ZGPAUX)
                ENDDO
              ENDIF

            ELSE
!              LMESSP=false
              DO JJPCT=NDGSA,NSLBR
                IF (NSLBCT(3,JJPCT) .EQ. 1) THEN
                  ISTROW  = MAX(1,NSLBCT(1,JJPCT))
                  IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
                  IST     = NCIST (ISTROW )
                  IEND    = NCIEND(IENDROW)
                  IPCT    = JJPCT
                  ILEN=IFLDT9*NPROMA*NREALEN
                  CALL PBREAD(IUNIT,ZGT9,ILEN,IRET)
                  IF( IRET.LT.0 )THEN
                    CALL ABOR1('RERESF: PROBLEM IN PBREAD - GT9')
                  ENDIF

                  CALL SC2WRG(NPROMA,IPCT,IFLDT9,NIOTMDT,NDGSA,
     &             GT9BUF,NLENGT9B,NSTAGT9B(IPCT),1,LIOTMDT,
     &             IST,IEND,NPCKFT9,NEXPBT9,ZGT9)

                ENDIF

              ENDDO

            ENDIF

            IF( MYPROC.EQ.1 )THEN
              CALL PBCLOSE(IUNIT,IRET)
              IF( IRET.NE.0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GT9')
              ENDIF
            ENDIF

          ELSE

            CALL MIOOPEN(CIOTMRF(1:I)//CTIME,NIOTMRF,'RAW',
     &       IMAXRECS,IUSERS,LTRACEIO,.TRUE.)
            INUMB   = 1
            IZBUFF  = 0
            IBUFLEN = 0
            CALL MIOBUFR(NIOTMRF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
            CALL MIOSREC(NIOTMRF,-1,0,IMAXRECS,0,0)

            DO JLAT=NDGSA,NSLBR

              IF(NSLBCT(3,JLAT).EQ.1) THEN
                IF(LRPOLE) THEN
                  ISTROW  = MAX(0,NSLBCT(1,JLAT))
                  IENDROW = MIN(NDGL+1,NSLBCT(2,JLAT))
                ELSE
                  ISTROW  = MAX(1,NSLBCT(1,JLAT))
                  IENDROW = MIN(NDGL,NSLBCT(2,JLAT))
                ENDIF
                IPCT = NLATPBF(ISTROW)
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)

                CALL SC2RDG(NPROMA,IPCT,IFLDT9,NIOTMRF,NDGSA,
     &           GT9BUF,NLENGT9B,NSTAGT9B(IPCT),1,.TRUE.,
     &           IST,IEND,NPCKFT9,NEXPBT9,ZGT9)
                CALL SC2WRG(NPROMA,IPCT,IFLDT9,NIOTMDT,NDGSA,
     &           GT9BUF,NLENGT9B,NSTAGT9B(IPCT),1,LIOTMDT,
     &           IST,IEND,NPCKFT9,NEXPBT9,ZGT9)
              ENDIF

            ENDDO
            CALL MIOCLOSE(NIOTMRF,'KEEP')

          ENDIF
        ENDIF

!*       4.2   READ SURFACE GRID-POINT DATA

        IMAXRECS = NDGEN-NDGSA+1
        I = INDEX(CIOSURF,' ')-1
        IF (.NOT.LCRAYPVP) THEN

          IF( MYPROC.EQ.1 )THEN
            CLFN=CIOSURF(1:I)//CTIME(1:IT)
            CALL PBOPEN(IUNIT,CLFN,'R',IRET)
            IF( IRET.NE.0 )THEN
              WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GPP,",
     &          " IRET=",I3," FILE=",A)')IRET,CLFN
              CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GPP')
            ENDIF
          ENDIF

          IF(LMESSP) THEN

            DO JF=1,NGP

! Read in gridpoint field and send to processors

              IF( MYPROC.EQ.1 )THEN
                CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('RERESF: PROBLEM IN PBREAD - GPP')
                ENDIF
                CALL ISNDGPF(ZBUF,ZREAL,JF,0)
              ENDIF

! Receive gridpoint field

              CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

              IF( NPROC.GT.1 )THEN
                CALL MPE_BARRIER(IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - GPP')
                ENDIF
              ENDIF
            ENDDO

            IF (NGP.GT.0) THEN
              DO JSTGLO=1,NGPTOT,NPROMA
                ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
                CALL SC2WRG(NGPTOT,IPCT,NGP,NIOGPP,NDGSA,
     &           GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &           JSTGLO,ICEND,NPCKFGP,NEXPBGP,ZGPAUX)
              ENDDO
            ENDIF

          ELSE
!            LMESSP=false

            DO JLAT=NDGSA,NSLBR
              IF (NSLBCT(3,JLAT) .EQ. 1) THEN
                ISTROW=MAX(1,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
                IPCT = NLATPBF(ISTROW)
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)
                ILEN=NGP*NPROMA*NREALEN
                CALL PBREAD(IUNIT,ZGP,ILEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('WRRESF: PROBLEM IN PBREAD - GPP')
                ENDIF

                CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &           GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &           IST,IEND,NPCKFGP,NEXPBGP,ZGP)
              ENDIF

            ENDDO

          ENDIF

          IF( MYPROC.EQ.1 )THEN
            CALL PBCLOSE(IUNIT,IRET)
            IF( IRET.NE.0 )THEN
              CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GPP')
            ENDIF
          ENDIF

        ELSE

          CALL MIOOPEN(CIOSURF(1:I)//CTIME,NIOSURF,'RAW',
     &     IMAXRECS,IUSERS,LTRACEIO,.TRUE.)
          INUMB   = 1
          IZBUFF  = 0
          IBUFLEN = 0
          CALL MIOBUFR(NIOSURF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
          CALL MIOSREC(NIOSURF,-1,0,IMAXRECS,0,0)

          DO JLAT=NDGSA,NSLBR

            IF(NSLBCT(3,JLAT).EQ.1) THEN
              IF(LRPOLE) THEN
                ISTROW  = MAX(0,NSLBCT(1,JLAT))
                IENDROW = MIN(NDGL+1,NSLBCT(2,JLAT))
              ELSE
                ISTROW  = MAX(1,NSLBCT(1,JLAT))
                IENDROW = MIN(NDGL,NSLBCT(2,JLAT))
              ENDIF
              IPCT = NLATPBF(ISTROW)
              IST  = NCIST(ISTROW)
              IEND = NCIEND(IENDROW)

              CALL SC2RDG(NPROMA,IPCT,NGP,NIOSURF,NDGSA,
     &         GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,.TRUE.,
     &         IST,IEND,NPCKFGP,NEXPBGP,ZGP)
              CALL SC2WRG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &         GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &         IST,IEND,NPCKFGP,NEXPBGP,ZGP)
            ENDIF

          ENDDO

          CALL MIOCLOSE(NIOSURF,'KEEP')

        ENDIF

!*       4.3   READ UPPER-AIR T GRID-POINT DATA

        IF(LGPUA) THEN
          I = INDEX(CIOGUARF,' ')-1
          IF (.NOT.LCRAYPVP) THEN

            IF( MYPROC.EQ.1 )THEN
              CLFN=CIOGUARF(1:I)//CTIME(1:IT)
              CALL PBOPEN(IUNIT,CLFN,'R',IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GPUA,",
     &            " IRET=",I3," FILE=",A)')IRET,CLFN
                CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GPUA')
              ENDIF
            ENDIF

            IF(LMESSP) THEN

              DO JF=1,NFGPUA

! Read in gridpoint field and send to processors

                IF( MYPROC.EQ.1 )THEN
                  CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
                  IF( IRET.LT.0 )THEN
                    CALL ABOR1('RERESF: PROBLEM IN PBREAD - GPUA')
                  ENDIF
                  CALL ISNDGPF(ZBUF,ZREAL,JF,0)
                ENDIF

! Receive gridpoint field

                CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

                IF( NPROC.GT.1 )THEN
                  CALL MPE_BARRIER(IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - GPUA')
                  ENDIF
                ENDIF
              ENDDO

              IF (NFGPUA.GT.0) THEN
                DO JSTGLO=1,NGPTOT,NPROMA
                  ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
                  CALL SC2WRG(NGPTOT,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &             GPUABUF,NLENGUB,NSTAGUB(IPCT),JSTGLO,LIOGPUA,
     &             JSTGLO,ICEND,NPCKFGU,NEXPBGU,ZGPAUX)
                ENDDO
              ENDIF

            ELSE
!             LMESSP=false
              DO JLAT=NDGSA,NSLBR

                IF(NSLBCT(3,JLAT).EQ.1) THEN
                  ISTROW=MAX(1,NSLBCT(1,JLAT))
                  IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
                  IPCT = NLATPBF(ISTROW)
                  IST  = NCIST(ISTROW)
                  IEND = NCIEND(IENDROW)
                  ILEN=NFGPUA*NPROMA*NREALEN
                  CALL PBREAD(IUNIT,ZGPUA,ILEN,IRET)
                  IF( IRET.LT.0 )THEN
                    CALL ABOR1('WRRESF: PROBLEM IN PBREAD - GPUA')
                  ENDIF

                  CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &             GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &             IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
                ENDIF

              ENDDO

            ENDIF

            IF( MYPROC.EQ.1 )THEN
              CALL PBCLOSE(IUNIT,IRET)
              IF( IRET.NE.0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GPUA')
              ENDIF
            ENDIF

          ELSE

            IMAXRECS = NDGEN-NDGSA+1
            CALL MIOOPEN(CIOGUARF(1:I)//CTIME,NIOGUARF,'RAW',
     &       IMAXRECS,IUSERS,LTRACEIO,.TRUE.)
            INUMB   = 1
            IZBUFF  = 0
            IBUFLEN = 0
            CALL MIOBUFR(NIOGUARF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
            CALL MIOSREC(NIOGUARF,-1,0,IMAXRECS,0,0)

            DO JLAT=NDGSA,NSLBR

              IF(NSLBCT(3,JLAT).EQ.1) THEN
                IF(LRPOLE) THEN
                  ISTROW  = MAX(0,NSLBCT(1,JLAT))
                  IENDROW = MIN(NDGL+1,NSLBCT(2,JLAT))
                ELSE
                  ISTROW  = MAX(1,NSLBCT(1,JLAT))
                  IENDROW = MIN(NDGL,NSLBCT(2,JLAT))
                ENDIF
                IPCT = NLATPBF(ISTROW)
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)

                CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGUARF,NDGSA,
     &           GPUABUF,NLENGUB,NSTAGUB(IPCT),1,.TRUE.,
     &           IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
                CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &           GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &           IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
              ENDIF

            ENDDO

            CALL MIOCLOSE(NIOGUARF,'KEEP')

          ENDIF
        ENDIF

!*       4.4   READ CUMULATED AND INSTANTANEOUS FLUXES GRID-POINT DATA

        IF (LCUMFU) THEN
          I = INDEX(CIOFURF,' ')-1
          IF (.NOT.LCRAYPVP) THEN

            IF( MYPROC.EQ.1 )THEN
              CLFN=CIOFURF(1:I)//CTIME(1:IT)
              CALL PBOPEN(IUNIT,CLFN,'R',IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - GFU,",
     &            " IRET=",I3," FILE=",A)')IRET,CLFN
                CALL ABOR1('RERESF: PROBLEM IN PBOPEN - GFU')
              ENDIF
            ENDIF

            IF(LMESSP) THEN

              DO JF=1,NFDCFU

! Read in gridpoint field and send to processors

                IF( MYPROC.EQ.1 )THEN
                  CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
                  IF( IRET.LT.0 )THEN
                    CALL ABOR1('RERESF: PROBLEM IN PBREAD - GFU')
                  ENDIF
                  CALL ISNDGPF(ZBUF,ZREAL,JF,0)
                ENDIF

! Receive gridpoint field

                CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

                IF( NPROC.GT.1 )THEN
                  CALL MPE_BARRIER(IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - GFU')
                  ENDIF
                ENDIF
              ENDDO

              IF (NFDCFU.GT.0) THEN
                DO JSTGLO=1,NGPTOT,NPROMA
                  ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
                  CALL SC2WRG(NGPTOT,IPCT,NFDCFU,NIOCFU,NDGSA,
     &             GFUBUF,NLENGFUB,NSTAGFUB(IPCT),JSTGLO,LIOCFU,
     &             JSTGLO,ICEND,NPCKFCF,NEXPBCF,ZGPAUX)
                ENDDO
              ENDIF
            
            ELSE
!            LMESSP=false LCRAYPVP=false

              DO JLAT=NDGSA,NSLBR

                IF(NSLBCT(3,JLAT).EQ.1) THEN
                  ISTROW=MAX(1,NSLBCT(1,JLAT))
                  IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
                  IPCT = NLATPBF(ISTROW)
                  IST  = NCIST(ISTROW)
                  IEND = NCIEND(IENDROW)
                  ILEN=NFDCFU*NPROMA*NREALEN
                  CALL PBREAD(IUNIT,ZCFU,ILEN,IRET)
                  IF( IRET.LT.0 )THEN
                    CALL ABOR1('WRRESF: PROBLEM IN PBREAD - GFU')
                  ENDIF

                  CALL SC2WRG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSA,
     &             GFUBUF,NLENGFUB,NSTAGFUB(IPCT),1,LIOCFU,
     &             IST,IEND,NPCKFCF,NEXPBCF,ZCFU)
                ENDIF

              ENDDO

            ENDIF

            IF( MYPROC.EQ.1 )THEN
              CALL PBCLOSE(IUNIT,IRET)
              IF( IRET.NE.0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - GFU')
              ENDIF
            ENDIF

          ELSE

            IMAXRECS = NDGEN-NDGSA+1
            CALL MIOOPEN(CIOFURF(1:I)//CTIME,NIOFURF,'RAW',IMAXRECS,
     &       IUSERS,LTRACEIO,.TRUE.)
            INUMB   = 1
            IZBUFF  = 0
            IBUFLEN = 0
            CALL MIOBUFR(NIOFURF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
            CALL MIOSREC(NIOFURF,-1,0,IMAXRECS,0,0)

            DO JLAT=NDGSA,NSLBR

              IF(NSLBCT(3,JLAT).EQ.1) THEN
                IF(LRPOLE) THEN
                  ISTROW  = MAX(0,NSLBCT(1,JLAT))
                  IENDROW = MIN(NDGL+1,NSLBCT(2,JLAT))
                ELSE
                  ISTROW  = MAX(1,NSLBCT(1,JLAT))
                  IENDROW = MIN(NDGL,NSLBCT(2,JLAT))
                ENDIF
                IPCT = NLATPBF(ISTROW)
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)

                CALL SC2RDG(NPROMA,IPCT,NFDCFU,NIOFURF,NDGSA,
     &           GFUBUF,NLENGFUB,NSTAGFUB(IPCT),1,.TRUE.,
     &           IST,IEND,NPCKFCF,NEXPBCF,ZCFU)
                CALL SC2WRG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSA,
     &           GFUBUF,NLENGFUB,NSTAGFUB(IPCT),1,LIOCFU,
     &           IST,IEND,NPCKFCF,NEXPBCF,ZCFU)
              ENDIF

            ENDDO

            CALL MIOCLOSE(NIOFURF,'KEEP')

          ENDIF
        ENDIF

        IF (LXFU) THEN
          I = INDEX(CIOXURF,' ')-1
          IF (.NOT.LCRAYPVP) THEN

            IF( MYPROC.EQ.1 )THEN
              CLFN=CIOXURF(1:I)//CTIME(1:IT)
              CALL PBOPEN(IUNIT,CLFN,'R',IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - XFU,",
     &            " IRET=",I3," FILE=",A)')IRET,CLFN
                CALL ABOR1('RERESF: PROBLEM IN PBOPEN - XFU')
              ENDIF
            ENDIF

            IF(LMESSP) THEN

              DO JF=1,NFDXFU

! Read in gridpoint field and send to processors

                IF( MYPROC.EQ.1 )THEN
                  CALL PBREAD(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
                  IF( IRET.LT.0 )THEN
                    CALL ABOR1('RERESF: PROBLEM IN PBREAD - XFU')
                  ENDIF
                  CALL ISNDGPF(ZBUF,ZREAL,JF,0)
                ENDIF

! Receive gridpoint field

                CALL IRCVGPF(ZGPAUX(1,JF),ZBUF,JF,0,1)

! Wait for input to complete before going on to next field

                IF( NPROC.GT.1 )THEN
                  CALL MPE_BARRIER(IERR)
                  IF( IERR.NE.0 )THEN
                    CALL ABOR1('RERESF: ERROR IN MPE_BARRIER - XFU')
                  ENDIF
                ENDIF
              ENDDO

              IF (NFDXFU.GT.0) THEN
                DO JSTGLO=1,NGPTOT,NPROMA
                  ICEND=MIN(JSTGLO+NPROMA-1,NGPTOT)
                  CALL SC2WRG(NGPTOT,IPCT,NFDXFU,NIOXFU,NDGSA,
     &             XFUBUF,NLENXFUB,NSTAXFUB(IPCT),JSTGLO,LIOXFU,
     &             JSTGLO,ICEND,NPCKFXF,NEXPBXF,ZGPAUX)
                ENDDO
              ENDIF

            ELSE
!             LMESSP=false LCRAYPVP=false

              DO JLAT=NDGSA,NSLBR

                IF(NSLBCT(3,JLAT).EQ.1) THEN
                  ISTROW=MAX(1,NSLBCT(1,JLAT))
                  IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
                  IPCT = NLATPBF(ISTROW)
                  IST  = NCIST(ISTROW)
                  IEND = NCIEND(IENDROW)
                  ILEN=NFDXFU*NPROMA*NREALEN
                  CALL PBREAD (IUNIT,ZXFU,ILEN,IRET)
                  IF( IRET.LT.0 )THEN
                    CALL ABOR1('WRRESF: PROBLEM IN PBREAD  - XFU')
                  ENDIF

                  CALL SC2WRG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSA,
     &             XFUBUF,NLENXFUB,NSTAXFUB(IPCT),1,LIOXFU,
     &             IST,IEND,NPCKFXF,NEXPBXF,ZXFU)
                ENDIF

              ENDDO

            ENDIF

            IF( MYPROC.EQ.1 )THEN
              CALL PBCLOSE(IUNIT,IRET)
              IF( IRET.NE.0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - XFU')
              ENDIF
            ENDIF

          ELSE

            CALL MIOOPEN(CIOXURF(1:I)//CTIME,NIOXURF,'RAW',IMAXRECS,
     &       IUSERS,LTRACEIO,.TRUE.)
            INUMB   = 1
            IZBUFF  = 0
            IBUFLEN = 0
            CALL MIOBUFR(NIOXURF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
            CALL MIOSREC(NIOXURF,-1,0,IMAXRECS,0,0)

            DO JLAT=NDGSA,NSLBR

              IF(NSLBCT(3,JLAT).EQ.1) THEN
                IF(LRPOLE) THEN
                  ISTROW  = MAX(0,NSLBCT(1,JLAT))
                  IENDROW = MIN(NDGL+1,NSLBCT(2,JLAT))
                ELSE
                  ISTROW  = MAX(1,NSLBCT(1,JLAT))
                  IENDROW = MIN(NDGL,NSLBCT(2,JLAT))
                ENDIF
                IPCT = NLATPBF(ISTROW)
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)

                CALL SC2RDG(NPROMA,IPCT,NFDXFU,NIOXURF,NDGSA,
     &           XFUBUF,NLENXFUB,NSTAXFUB(IPCT),1,.TRUE.,
     &           IST,IEND,NPCKFXF,NEXPBXF,ZXFU)
                CALL SC2WRG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSA,
     &           XFUBUF,NLENXFUB,NSTAXFUB(IPCT),1,LIOXFU,
     &           IST,IEND,NPCKFXF,NEXPBXF,ZXFU)
              ENDIF

            ENDDO

            CALL MIOCLOSE(NIOXURF,'KEEP')

          ENDIF
        ENDIF

        IF (LMESSP) THEN
          IF (ALLOCATED(ZGPAUX)) DEALLOCATE (ZGPAUX)
        ENDIF

!*       4.5  READ  DDH DATA

        IF (LSDDH ) THEN
          I = INDEX(CIODDHRF,' ')-1
          IF (.NOT.LCRAYPVP) THEN

            IF( MYPROC.EQ.1 )THEN
              CLFN=CIODDHRF(1:I)//CTIME(1:IT)
              CALL PBOPEN(IUNIT,CLFN,'R',IRET)
              IF( IRET.NE.0 )THEN
                WRITE(NULOUT,'("RERESF: PROBLEM IN PBOPEN - DDH,",
     &            " IRET=",I3," FILE=",A)')IRET,CLFN
                CALL ABOR1('RERESF: PROBLEM IN PBOPEN - DDH')
              ENDIF
              CALL PBREAD(IUNIT,IPROCA,NINTLEN,IRET)
              IF( IRET.LT.0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBREAD - DDH/NPROCA')
              ENDIF
              CALL PBREAD(IUNIT,IPROCB,NINTLEN,IRET)
              IF( IRET.LT.0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBREAD - DDH/NPROCB')
              ENDIF
              ISDDH=1
              IF( IPROCA.NE.NPROCA .OR. IPROCB.NE.NPROCB )THEN
                WRITE(NULOUT,'("RERESF: NPROCA/NPROCB DIFFERENT ON ",
     &            "DDH RESTART FILE, DDH TURNED OFF")')
                LSDDH=.FALSE.
                ISDDH=0
              ENDIF
              DO JROC=2,NPROC
                ITAG=MTAGDDHRES+JROC*10+1
                ISND=JROC
                ILEN=1
                CALL MPE_SEND(ISDDH,ILEN,MINTET,NPRCIDS(ISND),
     &                        ITAG,0,0,0,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1('RERESF: ERROR SENDING ISDDH')
                ENDIF
              ENDDO
            ENDIF

            IF( MYPROC.GT.1 )THEN
              ITAG=MTAGDDHRES+MYPROC*10+1
              IRCV=1
              ILEN=1
              CALL MPE_RECV(ISDDH,ILEN,MINTET,NPRCIDS(IRCV),
     &                      ITAG,0,0,0,ILRECV,IRCVID,IRCVTG,IERR)
              IF( IERR.LT.0 )THEN
                CALL ABOR1('RERESF: ERROR RECEIVING ISDDH')
              ENDIF
              LSDDH=ISDDH.EQ.1
            ENDIF

            IF( LSDDH )THEN
              CALL DDHRCV(HDCVB0,SIZE(HDCVB0),IUNIT)
              CALL DDHRCV(HDCVB1,SIZE(HDCVB1),IUNIT)
              CALL DDHRCV(HDCS0 ,SIZE(HDCS0 ),IUNIT)
              CALL DDHRCV(HDCS1 ,SIZE(HDCS1 ),IUNIT)
            ENDIF

            IF( MYPROC.EQ.1 )THEN
              CALL PBCLOSE(IUNIT,IRET)
              IF( IRET.NE.0 )THEN
                CALL ABOR1('RERESF: PROBLEM IN PBCLOSE - DDH')
              ENDIF
            ENDIF

          ELSE

            IMAXRECS = 1
            CALL MIOOPEN(CIODDHRF(1:I)//CTIME,NIODDHRF,'RAW',IMAXRECS,
     &       IUSERS,LTRACEIO,.TRUE.)
            INUMB   = 1
            IZBUFF  = 0
            IBUFLEN = 0
            CALL MIOBUFR(NIODDHRF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
            CALL MIOSREC(NIODDHRF,-1,0,IMAXRECS,0,0)

            ILENB=((2*NDHIDH*NDHTSK*((NFLEVG+1)*NDHCV+NDHCS)+511)
     &       /512)*512
            IREC = 1
            IB   = LOC(ZDDHBUF)
            ILEN = 0
            CALL MIOREAD (NIODDHRF,IREC,ILEN,IB,'WAIT')
            ISTA  = 1
            IWRDS = (NFLEVG+1)*NDHCV*NDHIDH*NDHTSK
            CALL EMPTB(IWRDS,HDCVB0,ZDDHBUF,ILENB,ISTA,1,1)
            CALL EMPTB(IWRDS,HDCVB1,ZDDHBUF,ILENB,ISTA,1,1)
            IWRDS = NDHCS*NDHIDH*NDHTSK
            CALL EMPTB(IWRDS,HDCS0,ZDDHBUF,ILENB,ISTA,1,1)
            CALL EMPTB(IWRDS,HDCS1,ZDDHBUF,ILENB,ISTA,1,1)

            CALL MIOCLOSE(NIODDHRF,'KEEP')

          ENDIF
        ENDIF

!     ------------------------------------------------------------------

!*       5.    IF COUPLED WITH WAM CORRECT BEGINNDATE.
!              ---------------------------------------

        IF (LWCOU) THEN
          IWSTEP=NSTAR2-1
          CALL INCDATE(CBEGDAT, (IWSTEP)*NINT(TSTEP))
          NDURAT=REAL(NSTOP-IWSTEP)*TSTEP/60.+0.01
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

