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
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NULRCF
      USE YOMCT0   , ONLY : NPROC    ,NPROCA   ,NPROCB   ,LCRAYPVP ,
     &            LIOTMDT  ,LIOGPP   ,LIOCFU   ,LIOXFU   ,LIOGPUA  ,
     &            LRPOLE   ,LMESSP
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NFLEV    ,
     &            NFLEVG   ,NPROMA   ,NFGPUA   ,NFLSUR   ,NG2D9    ,
     &            NG3D9    ,NSPEC2G  ,NSPEC2   ,NS3D     ,NS2D     ,
     &            LGPUA
      USE YOMSP    , ONLY : SPA3     ,SPA2
      USE YOMDPHY  , ONLY : NGP
      USE YOMIOS   , ONLY : CIOSPRF  ,CIOTMRF  ,CIOSURF  ,CIOFURF  ,
     &            CIODDHRF ,CIOXURF  ,CFRCF    ,CIOGUARF ,LTRACEIO ,
     &            NIOTMDT  ,NPCKFT9  ,NEXPBT9  ,NIOGPUA  ,NPCKFGU  ,
     &            NEXPBGU  ,NIOGPP   ,NPCKFGP  ,NEXPBGP  ,NIOCFU   ,
     &            NPCKFCF  ,NEXPBCF  ,NIOXFU   ,NPCKFXF  ,NEXPBXF  ,
     &            NIOSPRF  ,NIOTMRF  ,NIOSURF  ,NIOFURF  ,NIODDHRF ,
     &            NIOXURF  ,NIOGUARF
      USE YOMOP    , ONLY : LINC
      USE YOMDYN   , ONLY : TSTEP
      USE YOMGEM   , ONLY : NGPTOT   ,NGPTOTG  ,NGPTOTMX
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NLATPBF  ,
     &            NSLBR
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMGT9B  , ONLY : NLENGT9B ,GT9BUF   ,NSTAGT9B
      USE YOMRES   , ONLY : JPNRF    ,CRFTIME  ,CTIME    ,CSTEP    ,
     &            NUMRFS   ,N1RFS    ,N2RFS    ,LSDHM
      USE YOMCFU   , ONLY : NFDCFU   ,LCUMFU
      USE YOMGFUB  , ONLY : NLENGFUB ,GFUBUF   ,NSTAGFUB
      USE YOMXFU   , ONLY : NFDXFU   ,LXFU
      USE YOMXFUB  , ONLY : NLENXFUB ,XFUBUF   ,NSTAXFUB
      USE YOMLDDH  , ONLY : LSDDH
      USE YOMMDDH  , ONLY : NDHIDH   ,NDHTSK   ,NDHCS    ,NDHCV
      USE YOMTDDH  , ONLY : HDCVB0   ,HDCVB1   ,HDCS0    ,HDCS1
      USE YOMGRB   , ONLY : NSTEPLPP
      USE YOMGPUAB , ONLY : NLENGUB  ,GPUABUF  ,NSTAGUB
      USE YOMMP    , ONLY : NPRCIDS  ,MYPROC   ,MYSETB   ,NPTRLL   ,
     &            NBSETLEV ,NBSETSP
      USE YOMMPG   , ONLY : NPOSSP
      USE YOMMPI   , ONLY : MREALT
      USE YOMTAG   , ONLY : MTAGDISTSP
      USE YOMMSC   , ONLY : NINTLEN  ,NREALEN
      USE YOMMASS  , ONLY : GMASSI   ,GMASS0   ,GMASS9

      IMPLICIT LOGICAL(L)
#include "namrcf.h"
      REAL ZDDHBUF(((2*NDHIDH*NDHTSK*((NFLEV+1)*NDHCV+NDHCS)+511)
     &             /512)*512)
      REAL ZGT9(NPROMA,NG3D9*NFLEV+NG2D9)
      REAL ZGP(NPROMA,NGP)
      REAL ZGPUA(NPROMA,NFGPUA) 
      REAL ZCFU(NPROMA,NFDCFU) 
      REAL ZXFU(NPROMA,NFDXFU) 
      CHARACTER CLPROC*4
      CHARACTER*80 CLFN

      REAL ZSP(NSPEC2G)
      REAL ZREAL(NGPTOTMX)
      REAL ZBUF(NGPTOTG)
      REAL, ALLOCATABLE :: ZGPAUX(:,:)
      INTEGER LOC

      INTERFACE
#include "fillb.h"
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    PREAMBLE
!              --------

      IUSERS=1
      WRITE(CLPROC,'(''.'',I3.3)') MYPROC

!        1.1   FIND TIME STAMP

      IF (LSDHM) THEN
        IFCTIM=(NSTEP*TSTEP+0.5)/60.0
        IDAY =IFCTIM/24/60
        IHOUR=IFCTIM/60-IDAY*24
        IMIN =IFCTIM-IDAY*24*60-IHOUR*60
        WRITE(CTIME,'(I4.4,I2.2,I2.2)') IDAY,IHOUR,IMIN
      ELSE
        IF (LINC) THEN
          IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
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

!        The following tests of LCRAYPVP
!        should really test if the I/O scheme is switched off or on.
      IF (.NOT.LCRAYPVP) THEN
 
        CLFN=CIOSPRF(1:I1)//CTIME(1:IT)
        WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)') CLFN

        IF( MYPROC.EQ.1 )THEN
          CALL PBOPEN(IUNIT,CLFN,'W',IRET)
          IF( IRET.NE.0 )THEN
            WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - SPA,",
     &        " IRET=",I3," FILE=",A)')IRET,CLFN
            CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - SPA')
          ENDIF
        ENDIF


! Write out SPA3, a field at a time......................

        DO JVAR=1,NS3D
          DO JLEV=1,NFLEVG

! Send spectral field to processor 1

            IF( NBSETLEV(JLEV).EQ.MYSETB )THEN
              IF( NSPEC2.GT.0 )THEN
                ILOCLV=JLEV-NPTRLL(NBSETLEV(JLEV))+1
                ZSP(1:NSPEC2)=SPA3(ILOCLV,1:NSPEC2,JVAR)
                ISND=1
                ITAG=MTAGDISTSP+((JVAR-1)*NFLEVG+JLEV)*NPROC+MYPROC
                IF( NPROC.GT.1 )THEN
                  CALL MPE_SEND(ZSP,NSPEC2,MREALT,NPRCIDS(ISND),
     &                          ITAG,0,0,0,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1('WRRESF: ERROR IN MPE_SEND - SPA3')
                  ENDIF
                ENDIF
              ENDIF
            ENDIF

! Receive spectral field

            IF( MYPROC.EQ.1 )THEN
              DO JA=1,NPROCA
                ILEN = NPOSSP(JA+1)-NPOSSP(JA)
                IF( ILEN.GT.0 )THEN
                  IRCV = (NBSETLEV(JLEV)-1) * NPROCA + JA
                  ITAG = MTAGDISTSP+((JVAR-1)*NFLEVG+JLEV)*NPROC+IRCV
                  IF( NPROC.GT.1 )THEN
                    CALL MPE_RECV(ZSP(NPOSSP(JA)),ILEN,MREALT,
     &                            NPRCIDS(IRCV),ITAG,0,0,
     &                            0,ILENR,ISENDER,ITAGR,IERR)
                    IF( IERR.LT.0 )THEN
                      CALL ABOR1('WRRESF: ERROR IN MPE_RECV - SPA3')
                    ENDIF
                  ENDIF
                ENDIF
              ENDDO

! Write out spectral field

              CALL PBWRITE(IUNIT,ZSP,NSPEC2G*NREALEN,IRET)
              IF( IRET.LT.0 )THEN
                CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - SPA3')
              ENDIF
            ENDIF

! Wait for output to complete before going on to next field

            IF( NPROC.GT.1 )THEN
              CALL MPE_BARRIER(IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1('WRRESF: ERROR IN MPE_BARRIER - SPA3')
              ENDIF
            ENDIF
          ENDDO
        ENDDO


! Write out SPA2, a field at a time......................

        DO JVAR=1,NS2D

! Send spectral field to processor 1

          IF( NBSETSP.EQ.MYSETB )THEN
            IF( NSPEC2.GT.0 )THEN
              ZSP(1:NSPEC2)=SPA2(1:NSPEC2,JVAR)
              ISND=1
              ITAG=MTAGDISTSP+(JVAR-1)*NPROC+MYPROC
              IF( NPROC.GT.1 )THEN
                CALL MPE_SEND(ZSP,NSPEC2,MREALT,NPRCIDS(ISND),
     &                        ITAG,0,0,0,IERR)
                IF( IERR.LT.0 )THEN
                  CALL ABOR1('WRRESF: ERROR IN MPE_SEND - SPA2')
                ENDIF
              ENDIF
            ENDIF
          ENDIF

! Receive spectral field

          IF( MYPROC.EQ.1 )THEN
            DO JA=1,NPROCA
              ILEN = NPOSSP(JA+1)-NPOSSP(JA)
              IF( ILEN.GT.0 )THEN
                IRCV = (NBSETSP-1) * NPROCA + JA
                ITAG = MTAGDISTSP+(JVAR-1)*NPROC+IRCV
                IF( NPROC.GT.1 )THEN
                  CALL MPE_RECV(ZSP(NPOSSP(JA)),ILEN,MREALT,
     &                          NPRCIDS(IRCV),ITAG,0,0,
     &                          0,ILENR,ISENDER,ITAGR,IERR)
                  IF( IERR.LT.0 )THEN
                    CALL ABOR1('WRRESF: ERROR IN MPE_RECV - SPA2')
                  ENDIF
                ENDIF
              ENDIF
            ENDDO

! Write out spectral field

            CALL PBWRITE(IUNIT,ZSP,NSPEC2G*NREALEN,IRET)
            IF( IRET.LT.0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - SPA2')
            ENDIF
          ENDIF

! Wait for output to complete before going on to next field

          IF( NPROC.GT.1 )THEN
            CALL MPE_BARRIER(IERR)
            IF( IERR.NE.0 )THEN
              CALL ABOR1('WRRESF: ERROR IN MPE_BARRIER - SPA2')
            ENDIF
          ENDIF

        ENDDO

        IF( MYPROC.EQ.1 )THEN
          CALL PBCLOSE(IUNIT,IRET)
          IF( IRET.NE.0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - SPA')
          ENDIF
        ENDIF

      ELSE

        IMAXRECS=2
        CALL MIOOPEN(CIOSPRF(1:I1)//CTIME,NIOSPRF,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
        WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')
     &   CIOSPRF(1:I1)//CTIME
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(NIOSPRF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(NIOSPRF,-1,0,IMAXRECS,0,0)

        IREC=1
        IB  =LOC(SPA3)
        ILEN=NS3D*NSPEC2*NFLSUR
        CALL MIOWRITE(NIOSPRF,IREC,ILEN,IB,'WAIT')
        IREC=2
        IB  =LOC(SPA2)
        ILEN=NS2D*NSPEC2
        CALL MIOWRITE(NIOSPRF,IREC,ILEN,IB,'WAIT')

        CALL MIOCLOSE(NIOSPRF,'KEEP')

      ENDIF

!     ------------------------------------------------------------------

!*       3.    WRITE UPPER-AIR AND SURFACE DATA
!              --------------------------------

      IF (LMESSP) THEN
        IPCT=1
        IMAXFLDS=MAX(NGP,NFGPUA,NFDCFU,NG3D9*NFLEV+NG2D9)
        ALLOCATE (ZGPAUX(NPROMA,IMAXFLDS))
      ENDIF

      I2=INDEX(CIOTMRF,' ')-1

      IF (.NOT.LCRAYPVP) THEN

        CLFN=CIOTMRF(1:I2)//CTIME(1:IT)
        WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

        IF( MYPROC.EQ.1 )THEN
          CALL PBOPEN(IUNIT,CLFN,'W',IRET)
          IF( IRET.NE.0 )THEN
            WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - GT9,",
     &        " IRET=",I3," FILE=",A)')IRET,CLFN
            CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - GT9')
          ENDIF
        ENDIF

        IFLDT9=NG3D9*NFLEV+NG2D9

        IF(LMESSP) THEN

          DO JF=1,IFLDT9

! Send gridpoint field to processor 1
! To avoid the need for a full temporary copy of GT9BUF it
! is necessary to read GT9BUF for every field sent. I.e. the
! help array is dimensioned using NPROMA : ZGPAUX(NPROMA,IFLDT9)

            DO JSTGLO=1,NGPTOT,NPROMA
              IST=1
              IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
              CALL SC2RDG(NPROMA,IPCT,IFLDT9,NIOTMDT,NDGSA,
     &         GT9BUF,NLENGT9B,NSTAGT9B(IPCT),JSTGLO,LIOTMDT,
     &         IST,IEND,NPCKFT9,NEXPBT9,ZGPAUX)
              
              DO J=JSTGLO,JSTGLO+IEND-IST+1
                ZREAL(J)=ZGPAUX(J-JSTGLO+1,JF)
              ENDDO
            ENDDO

            CALL OSNDGPF(ZREAL,JF,0,1)

! Receive gridpoint field and write out

            IF( MYPROC.EQ.1 )THEN
              CALL ORCVGPF(ZBUF,ZREAL,JF,0)
              CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
              IF( IRET.LT.0 )THEN
                CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GT9')
              ENDIF
            ENDIF

! Wait for output to complete before going on to next field

            IF( NPROC.GT.1 )THEN
              CALL MPE_BARRIER(IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1('WRRESF: ERROR IN MPE_BARRIER - GT9')
              ENDIF
            ENDIF
          ENDDO

        ELSE
!         LMESSP=false LCRAYPVP=false
          DO JJPCT=NDGSA,NSLBR
            IF (NSLBCT(3,JJPCT) .EQ. 1) THEN
              ISTROW  = MAX(1,NSLBCT(1,JJPCT))
              IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
              IST     = NCIST (ISTROW )
              IEND    = NCIEND(IENDROW)
              IPCT    = JJPCT

              CALL SC2RDG(NPROMA,IPCT,IFLDT9,NIOTMDT,NDGSA,
     &         GT9BUF,NLENGT9B,NSTAGT9B(IPCT),1,LIOTMDT,
     &         IST,IEND,NPCKFT9,NEXPBT9,ZGT9)
              ILEN=IFLDT9*NPROMA*NREALEN
              CALL PBWRITE(IUNIT,ZGT9,ILEN,IRET)
              IF( IRET.LT.0 )THEN
                CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GT9')
              ENDIF
            ENDIF
          ENDDO

        ENDIF

        IF( MYPROC.EQ.1 )THEN
          CALL PBCLOSE(IUNIT,IRET)
          IF( IRET.NE.0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - GT9')
          ENDIF
        ENDIF

      ELSE

!       LCRAYPVP=true

        CALL TSKVAL(ITASK,IGPTSK)

        IF(NSTEP.GT.0) THEN
          LLFSTEP=.FALSE.
        ELSE
          LLFSTEP=.TRUE.
        ENDIF
        LLREAD=.NOT.LLFSTEP
        LLWRITE=.NOT.LLFSTEP
        IFLDT9=NG3D9*NFLEV+NG2D9

!*       3.1   WRITE UPPER-AIR T-DT GRID-POINT DATA

        IMAXRECS=NDGEN-NDGSA+1
        CALL MIOOPEN(CIOTMRF(1:I2)//CTIME,NIOTMRF,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
        WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')
     &   CIOTMRF(1:I2)//CTIME
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(NIOTMRF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(NIOTMRF,-1,0,IMAXRECS,0,0)

        DO JLAT=NDGSA,NSLBR

          IF(NSLBCT(3,JLAT).EQ.1) THEN
            IF(LRPOLE) THEN
              ISTROW=MAX(0,NSLBCT(1,JLAT))
              IENDROW=MIN(NDGL+1,NSLBCT(2,JLAT))
            ELSE
              ISTROW=MAX(1,NSLBCT(1,JLAT))
              IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
            ENDIF
            IPCT = NLATPBF(ISTROW)
            IST  = NCIST(ISTROW)
            IEND = NCIEND(IENDROW)

            CALL SC2RDG(NPROMA,IPCT,IFLDT9,NIOTMDT,NDGSA,
     &       GT9BUF,NLENGT9B,NSTAGT9B(IPCT),1,LIOTMDT,
     &       IST,IEND,NPCKFT9,NEXPBT9,ZGT9)
            CALL SC2WRG(NPROMA,IPCT,IFLDT9,NIOTMRF,NDGSA,
     &       GT9BUF,NLENGT9B,NSTAGT9B(IPCT),1,.TRUE.,
     &       IST,IEND,NPCKFT9,NEXPBT9,ZGT9)
          ENDIF

        ENDDO
        CALL MIOCLOSE(NIOTMRF,'KEEP')

      ENDIF

!*       3.2   WRITE SURFACE GRID-POINT DATA

      I3=INDEX(CIOSURF,' ')-1
      IF (.NOT.LCRAYPVP) THEN

        CLFN=CIOSURF(1:I3)//CTIME(1:IT)
        WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

        IF( MYPROC.EQ.1 )THEN
          CALL PBOPEN(IUNIT,CLFN,'W',IRET)
          IF( IRET.NE.0 )THEN
            WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - GPP,",
     &        " IRET=",I3," FILE=",A)')IRET,CLFN
            CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - GPP')
          ENDIF
        ENDIF

        IF(LMESSP) THEN
!         LMESSP=true, LCRAYPVP=false

          DO JF=1,NGP

! Send gridpoint field to processor 1
! To avoid the need for a full temporary copy of GPPBUF it
! is necessary to read GPPBUF for every field sent. I.e. the
! help array is dimensioned using NPROMA : ZGPAUX(NPROMA,NGP)

            DO JSTGLO=1,NGPTOT,NPROMA
              IST=1
              IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
              CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &         GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,LIOGPP,
     &         IST,IEND,NPCKFGP,NEXPBGP,ZGPAUX)
              
              DO J=JSTGLO,JSTGLO+IEND-IST+1
                ZREAL(J)=ZGPAUX(J-JSTGLO+1,JF)
              ENDDO
            ENDDO
            CALL OSNDGPF(ZREAL,JF,0,1)

! Receive gridpoint field and write out

            IF( MYPROC.EQ.1 )THEN
              CALL ORCVGPF(ZBUF,ZREAL,JF,0)
              CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
              IF( IRET.LT.0 )THEN
                CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GPP')
              ENDIF
            ENDIF

! Wait for output to complete before going on to next field

            IF( NPROC.GT.1 )THEN
              CALL MPE_BARRIER(IERR)
              IF( IERR.NE.0 )THEN
                CALL ABOR1('WRRESF: ERROR IN MPE_BARRIER - GPP')
              ENDIF
            ENDIF
          ENDDO

        ELSE
!         LMESSP=false LCRAYPVP=false
          DO JLAT=NDGSA,NSLBR
            IF (NSLBCT(3,JLAT) .EQ. 1) THEN
              ISTROW=MAX(1,NSLBCT(1,JLAT))
              IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
              IPCT = NLATPBF(ISTROW)
              IST  = NCIST(ISTROW)
              IEND = NCIEND(IENDROW)

              CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &         GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &         IST,IEND,NPCKFGP,NEXPBGP,ZGP)
              ILEN=NGP*NPROMA*NREALEN
              CALL PBWRITE(IUNIT,ZGP,ILEN,IRET)
              IF( IRET.LT.0 )THEN
                CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GPP')
              ENDIF
            ENDIF
          ENDDO

        ENDIF

        IF( MYPROC.EQ.1 )THEN
          CALL PBCLOSE(IUNIT,IRET)
          IF( IRET.NE.0 )THEN
            CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - GPP')
          ENDIF
        ENDIF

      ELSE

        CALL MIOOPEN(CIOSURF(1:I3)//CTIME,NIOSURF,'RAW',IMAXRECS,IUSERS,
     &   LTRACEIO,.TRUE.)
        WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')
     &   CIOSURF(1:I3)//CTIME
        INUMB=1
        IZBUFF=0
        IBUFLEN=0
        CALL MIOBUFR(NIOSURF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
        CALL MIOSREC(NIOSURF,-1,0,IMAXRECS,0,0)

        DO JLAT=NDGSA,NSLBR

          IF(NSLBCT(3,JLAT).EQ.1) THEN
            IF(LRPOLE) THEN
              ISTROW=MAX(0,NSLBCT(1,JLAT))
              IENDROW=MIN(NDGL+1,NSLBCT(2,JLAT))
            ELSE
              ISTROW=MAX(1,NSLBCT(1,JLAT))
              IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
            ENDIF
            IPCT = NLATPBF(ISTROW)
            IST  = NCIST(ISTROW)
            IEND = NCIEND(IENDROW)

            CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &       GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &       IST,IEND,NPCKFGP,NEXPBGP,ZGP)
            CALL SC2WRG(NPROMA,IPCT,NGP,NIOSURF,NDGSA,
     &       GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,.TRUE.,
     &       IST,IEND,NPCKFGP,NEXPBGP,ZGP)
          ENDIF

        ENDDO

        CALL MIOCLOSE(NIOSURF,'KEEP')

      ENDIF

!*       3.3   WRITE UPPER-AIR T GRID-POINT DATA


      IF(LGPUA) THEN
        IMAXRECS=NDGEN-NDGSA+1
        I4=INDEX(CIOGUARF,' ')-1
        IF (.NOT.LCRAYPVP) THEN

          CLFN=CIOGUARF(1:I4)//CTIME(1:IT)
          WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

          IF( MYPROC.EQ.1 )THEN
            CALL PBOPEN(IUNIT,CLFN,'W',IRET)
            IF( IRET.NE.0 )THEN
              WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - GPUA,",
     &          " IRET=",I3," FILE=",A)')IRET,CLFN
              CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - GPUA')
            ENDIF
          ENDIF

          IF(LMESSP) THEN
!            LMESSP=true LCRAPPVP=false

            DO JF=1,NFGPUA

! Send gridpoint field to processor 1
! To avoid the need for a full temporary copy of GPUABUF it
! is necessary to read GPUABUF for every field sent. I.e. the
! help array is dimensioned using NPROMA : ZGPAUX(NPROMA,NFGPUA)

              DO JSTGLO=1,NGPTOT,NPROMA
                IST=1
                IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
                CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &           GPUABUF,NLENGUB,NSTAGUB(IPCT),JSTGLO,LIOGPUA,
     &           IST,IEND,NPCKFGU,NEXPBGU,ZGPAUX)
              
                DO J=JSTGLO,JSTGLO+IEND-IST+1
                  ZREAL(J)=ZGPAUX(J-JSTGLO+1,JF)
                ENDDO
              ENDDO

              CALL OSNDGPF(ZREAL,JF,0,1)

! Receive gridpoint field and write out

              IF( MYPROC.EQ.1 )THEN
                CALL ORCVGPF(ZBUF,ZREAL,JF,0)
                CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GPUA')
                ENDIF
              ENDIF

! Wait for output to complete before going on to next field

              IF( NPROC.GT.1 )THEN
                CALL MPE_BARRIER(IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1('WRRESF: ERROR IN MPE_BARRIER - GPUA')
                ENDIF
              ENDIF
            ENDDO

          ELSE
!            LMESSP=false LCRAPPVP=false
            DO JLAT=NDGSA,NSLBR

              IF(NSLBCT(3,JLAT).EQ.1) THEN
                ISTROW=MAX(1,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
                IPCT = NLATPBF(ISTROW)
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)

                CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &           GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &           IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
                ILEN=NFGPUA*NPROMA*NREALEN
                CALL PBWRITE(IUNIT,ZGPUA,ILEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GPUA')
                ENDIF
              ENDIF

            ENDDO

          ENDIF

          IF( MYPROC.EQ.1 )THEN
            CALL PBCLOSE(IUNIT,IRET)
            IF( IRET.NE.0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - GPUA')
            ENDIF
          ENDIF

        ELSE

          CALL MIOOPEN(CIOGUARF(1:I4)//CTIME,NIOGUARF,'RAW',
     &     IMAXRECS,IUSERS,LTRACEIO,.TRUE.)
          WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')
     &     CIOGUARF(1:I4)//CTIME
          INUMB=1
          IZBUFF=0
          IBUFLEN=0
          CALL MIOBUFR(NIOGUARF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
          CALL MIOSREC(NIOGUARF,-1,0,IMAXRECS,0,0)

          DO JLAT=NDGSA,NSLBR

            IF(NSLBCT(3,JLAT).EQ.1) THEN
              IF(LRPOLE) THEN
                ISTROW=MAX(0,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL+1,NSLBCT(2,JLAT))
              ELSE
                ISTROW=MAX(1,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
              ENDIF
              IPCT = NLATPBF(ISTROW)
              IST  = NCIST(ISTROW)
              IEND = NCIEND(IENDROW)

              CALL SC2RDG(NPROMA,IPCT,NFGPUA,NIOGPUA,NDGSA,
     &         GPUABUF,NLENGUB,NSTAGUB(IPCT),1,LIOGPUA,
     &         IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
              CALL SC2WRG(NPROMA,IPCT,NFGPUA,NIOGUARF,NDGSA,
     &         GPUABUF,NLENGUB,NSTAGUB(IPCT),1,.TRUE.,
     &         IST,IEND,NPCKFGU,NEXPBGU,ZGPUA)
            ENDIF

          ENDDO

          CALL MIOCLOSE(NIOGUARF,'KEEP')

        ENDIF
      ENDIF

!*       3.4  WRITE CUMULATED AND INSTANTANEOUS FLUXES GRID-POINT DATA

      IF (LCUMFU) THEN
        I5=INDEX(CIOFURF,' ')-1
        IF (.NOT.LCRAYPVP) THEN

          CLFN=CIOFURF(1:I5)//CTIME(1:IT)
          WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

          IF( MYPROC.EQ.1 )THEN
            CALL PBOPEN(IUNIT,CLFN,'W',IRET)
            IF( IRET.NE.0 )THEN
              WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - GFU,",
     &          " IRET=",I3," FILE=",A)')IRET,CLFN
              CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - GFU')
            ENDIF
          ENDIF

          IF(LMESSP) THEN
!            LMESSP=true LCRAYPVP=false

            DO JF=1,NFDCFU

! Send gridpoint field to processor 1
! To avoid the need for a full temporary copy of GPUABUF it
! is necessary to read GPUABUF for every field sent. I.e. the
! help array is dimensioned using NPROMA : ZGPAUX(NPROMA,NFGPUA)

              DO JSTGLO=1,NGPTOT,NPROMA
                IST=1
                IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
                CALL SC2RDG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSA,
     &           GFUBUF,NLENGFUB,NSTAGFUB(IPCT),JSTGLO,LIOCFU,
     &           IST,IEND,NPCKFCF,NEXPBCF,ZGPAUX)
              
                DO J=JSTGLO,JSTGLO+IEND-IST+1
                  ZREAL(J)=ZGPAUX(J-JSTGLO+1,JF)
                ENDDO
              ENDDO

              CALL OSNDGPF(ZREAL,JF,0,1)

! Receive gridpoint field and write out

              IF( MYPROC.EQ.1 )THEN
                CALL ORCVGPF(ZBUF,ZREAL,JF,0)
                CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GFU')
                ENDIF
              ENDIF

! Wait for output to complete before going on to next field

              IF( NPROC.GT.1 )THEN
                CALL MPE_BARRIER(IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1('WRRESF: ERROR IN MPE_BARRIER - GFU')
                ENDIF
              ENDIF
            ENDDO

          ELSE
!            LMESSP=false LCRAYPVP=false

            DO JLAT=NDGSA,NSLBR

              IF(NSLBCT(3,JLAT).EQ.1) THEN
                ISTROW=MAX(1,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
                IPCT = NLATPBF(ISTROW)
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)

                CALL SC2RDG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSA,
     &           GFUBUF,NLENGFUB,NSTAGFUB(IPCT),1,LIOCFU,
     &           IST,IEND,NPCKFCF,NEXPBCF,ZCFU)
                ILEN=NFDCFU*NPROMA*NREALEN
                CALL PBWRITE(IUNIT,ZCFU,ILEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - GFU')
                ENDIF
              ENDIF

            ENDDO

          ENDIF

          IF( MYPROC.EQ.1 )THEN
            CALL PBCLOSE(IUNIT,IRET)
            IF( IRET.NE.0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - GFU')
            ENDIF
          ENDIF

        ELSE

          CALL MIOOPEN(CIOFURF(1:I5)//CTIME,NIOFURF,'RAW',IMAXRECS,
     &     IUSERS,LTRACEIO,.TRUE.)
          WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')
     &     CIOFURF(1:I5)//CTIME
          INUMB=1
          IZBUFF=0
          IBUFLEN=0
          CALL MIOBUFR(NIOFURF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
          CALL MIOSREC(NIOFURF,-1,0,IMAXRECS,0,0)

          DO JLAT=NDGSA,NSLBR

            IF(NSLBCT(3,JLAT).EQ.1) THEN
              IF(LRPOLE) THEN
                ISTROW=MAX(0,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL+1,NSLBCT(2,JLAT))
              ELSE
                ISTROW=MAX(1,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
              ENDIF
              IPCT = NLATPBF(ISTROW)
              IST  = NCIST(ISTROW)
              IEND = NCIEND(IENDROW)

              CALL SC2RDG(NPROMA,IPCT,NFDCFU,NIOCFU,NDGSA,
     &         GFUBUF,NLENGFUB,NSTAGFUB(IPCT),1,LIOCFU,
     &         IST,IEND,NPCKFCF,NEXPBCF,ZCFU)
              CALL SC2WRG(NPROMA,IPCT,NFDCFU,NIOFURF,NDGSA,
     &         GFUBUF,NLENGFUB,NSTAGFUB(IPCT),1,.TRUE.,
     &         IST,IEND,NPCKFCF,NEXPBCF,ZCFU)
            ENDIF

          ENDDO

          CALL MIOCLOSE(NIOFURF,'KEEP')

        ENDIF
      ENDIF

      IF (LXFU) THEN
        I6=INDEX(CIOXURF,' ')-1
        IF (.NOT.LCRAYPVP) THEN

          CLFN=CIOXURF(1:I6)//CTIME(1:IT)
          WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

          IF( MYPROC.EQ.1 )THEN
            CALL PBOPEN(IUNIT,CLFN,'W',IRET)
            IF( IRET.NE.0 )THEN
              WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - XFU,",
     &          " IRET=",I3," FILE=",A)')IRET,CLFN
              CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - XFU')
            ENDIF
          ENDIF

          IF(LMESSP) THEN
!            LMESSP=true LCRAYPVP=false

            DO JF=1,NFDXFU

! Send gridpoint field to processor 1
! To avoid the need for a full temporary copy of GPUABUF it
! is necessary to read GPUABUF for every field sent. I.e. the
! help array is dimensioned using NPROMA : ZGPAUX(NPROMA,NFGPUA)

              DO JSTGLO=1,NGPTOT,NPROMA
                IST=1
                IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)
                CALL SC2RDG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSA,
     &           XFUBUF,NLENXFUB,NSTAXFUB(IPCT),JSTGLO,LIOXFU,
     &           IST,IEND,NPCKFXF,NEXPBXF,ZGPAUX)
              
                DO J=JSTGLO,JSTGLO+IEND-IST+1
                  ZREAL(J)=ZGPAUX(J-JSTGLO+1,JF)
                ENDDO
              ENDDO

              CALL OSNDGPF(ZREAL,JF,0,1)

! Receive gridpoint field and write out

              IF( MYPROC.EQ.1 )THEN
                CALL ORCVGPF(ZBUF,ZREAL,JF,0)
                CALL PBWRITE(IUNIT,ZBUF,NGPTOTG*NREALEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XFU')
                ENDIF
              ENDIF

! Wait for output to complete before going on to next field

              IF( NPROC.GT.1 )THEN
                CALL MPE_BARRIER(IERR)
                IF( IERR.NE.0 )THEN
                  CALL ABOR1('WRRESF: ERROR IN MPE_BARRIER - XFU')
                ENDIF
              ENDIF
            ENDDO

          ELSE
!            LMESSP=false LCRAYPVP=false

            DO JLAT=NDGSA,NSLBR

              IF(NSLBCT(3,JLAT).EQ.1) THEN
                ISTROW=MAX(1,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
                IPCT = NLATPBF(ISTROW)
                IST  = NCIST(ISTROW)
                IEND = NCIEND(IENDROW)

                CALL SC2RDG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSA,
     &           XFUBUF,NLENXFUB,NSTAXFUB(IPCT),1,LIOXFU,
     &           IST,IEND,NPCKFXF,NEXPBXF,ZXFU)
                ILEN=NFDXFU*NPROMA*NREALEN
                CALL PBWRITE(IUNIT,ZXFU,ILEN,IRET)
                IF( IRET.LT.0 )THEN
                  CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - XFU')
                ENDIF
              ENDIF

            ENDDO

          ENDIF

          IF( MYPROC.EQ.1 )THEN
            CALL PBCLOSE(IUNIT,IRET)
            IF( IRET.NE.0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - XFU')
            ENDIF
          ENDIF

        ELSE

          CALL MIOOPEN(CIOXURF(1:I6)//CTIME,NIOXURF,'RAW',IMAXRECS,
     &     IUSERS,LTRACEIO,.TRUE.)
          WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')
     &     CIOXURF(1:I6)//CTIME
          INUMB=1
          IZBUFF=0
          IBUFLEN=0
          CALL MIOBUFR(NIOXURF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
          CALL MIOSREC(NIOXURF,-1,0,IMAXRECS,0,0)

          DO JLAT=NDGSA,NSLBR

            IF(NSLBCT(3,JLAT).EQ.1) THEN
              IF(LRPOLE) THEN
                ISTROW=MAX(0,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL+1,NSLBCT(2,JLAT))
              ELSE
                ISTROW=MAX(1,NSLBCT(1,JLAT))
                IENDROW=MIN(NDGL,NSLBCT(2,JLAT))
              ENDIF
              IPCT = NLATPBF(ISTROW)
              IST  = NCIST(ISTROW)
              IEND = NCIEND(IENDROW)

              CALL SC2RDG(NPROMA,IPCT,NFDXFU,NIOXFU,NDGSA,
     &         XFUBUF,NLENXFUB,NSTAXFUB(IPCT),1,LIOXFU,
     &         IST,IEND,NPCKFXF,NEXPBXF,ZXFU)
              CALL SC2WRG(NPROMA,IPCT,NFDXFU,NIOXURF,NDGSA,
     &         XFUBUF,NLENXFUB,NSTAXFUB(IPCT),1,.TRUE.,
     &         IST,IEND,NPCKFXF,NEXPBXF,ZXFU)
            ENDIF

          ENDDO


          CALL MIOCLOSE(NIOXURF,'KEEP')

        ENDIF
      ENDIF

      IF (LMESSP) THEN
        IF (ALLOCATED(ZGPAUX)) DEALLOCATE(ZGPAUX)
      ENDIF

!*       3.5  WRITE DDH DATA

      IF (LSDDH ) THEN
        I7=INDEX(CIODDHRF,' ')-1
        IF (.NOT.LCRAYPVP) THEN

          CLFN=CIODDHRF(1:I7)//CTIME(1:IT)
          WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')CLFN

          IF( MYPROC.EQ.1 )THEN
            CALL PBOPEN(IUNIT,CLFN,'W',IRET)
            IF( IRET.NE.0 )THEN
              WRITE(NULOUT,'("WRRESF: PROBLEM IN PBOPEN - DDH,",
     &          " IRET=",I3," FILE=",A)')IRET,CLFN
              CALL ABOR1('WRRESF: PROBLEM IN PBOPEN - DDH')
            ENDIF

            CALL PBWRITE(IUNIT,NPROCA,NINTLEN,IRET)
            IF( IRET.LT.0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - DDH/NPROCA')
            ENDIF
            CALL PBWRITE(IUNIT,NPROCB,NINTLEN,IRET)
            IF( IRET.LT.0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBWRITE - DDH/NPROCB')
            ENDIF
          ENDIF

          CALL DDHSND(HDCVB0,SIZE(HDCVB0),IUNIT)
          CALL DDHSND(HDCVB1,SIZE(HDCVB1),IUNIT)
          CALL DDHSND(HDCS0 ,SIZE(HDCS0 ),IUNIT)
          CALL DDHSND(HDCS1 ,SIZE(HDCS1 ),IUNIT)

          IF( MYPROC.EQ.1 )THEN
            CALL PBCLOSE(IUNIT,IRET)
            IF( IRET.NE.0 )THEN
              CALL ABOR1('WRRESF: PROBLEM IN PBCLOSE - DDH')
            ENDIF
          ENDIF

        ELSE

          IMAXRECS=1
          IUSERS=1
          CALL MIOOPEN(CIODDHRF(1:I7)//CTIME,NIODDHRF,'RAW',IMAXRECS,
     &     IUSERS,LTRACEIO,.TRUE.)
          WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART FILE '',A)')
     &     CIODDHRF(1:I7)//CTIME
          INUMB=1
          IZBUFF=0
          IBUFLEN=0
          CALL MIOBUFR(NIODDHRF,INUMB,IZBUFF,IZBUFF,IBUFLEN)
          CALL MIOSREC(NIODDHRF,-1,0,IMAXRECS,0,0)

          ILENB=((2*NDHIDH*NDHTSK*((NFLEV+1)*NDHCV+NDHCS)+511)
     &     /512)*512
          ISTA=1
          IWRDS=(NFLEV+1)*NDHCV*NDHIDH*NDHTSK
          CALL FILLB(IWRDS,HDCVB0,ZDDHBUF,ILENB,ISTA,1,1)
          CALL FILLB(IWRDS,HDCVB1,ZDDHBUF,ILENB,ISTA,1,1)
          IWRDS=NDHCS*NDHIDH*NDHTSK
          CALL FILLB(IWRDS,HDCS0,ZDDHBUF,ILENB,ISTA,1,1)
          CALL FILLB(IWRDS,HDCS1,ZDDHBUF,ILENB,ISTA,1,1)
          IREC=1
          IB  =LOC(ZDDHBUF)
          ILEN=ILENB
          CALL MIOWRITE(NIODDHRF,IREC,ILEN,IB,'WAIT')

          CALL MIOCLOSE(NIODDHRF,'KEEP')

        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       4.    WRITE RESTART CONTROL FILE
!              --------------------------

      IF( MYPROC.EQ.1) THEN

!        4.1   MODIFY CONTENTS OF NAMELIST

        WRITE(CSTEP,'(I8)') NSTEP

!        4.2   WRITE FILE


        OPEN  (NULRCF,FILE=CFRCF,DELIM="QUOTE")
        WRITE (NULRCF,NAMRCF)
        CLOSE (NULRCF,STATUS='KEEP')
        WRITE(UNIT=NULOUT,FMT='('' CREATE RESTART CONTROL FILE '',A)')
     &   CFRCF
      ENDIF

!     ------------------------------------------------------------------

!*       5.    CONTROL NUMBER OF RESTART FILES
!              -------------------------------


      IF(NUMRFS.GT.0) THEN

!        5.1   HOW MANY EXIST NOW?

        IF(N2RFS.GE.N1RFS) THEN
          INUM=N2RFS-N1RFS
        ELSE
          INUM=JPNRF+N2RFS-N1RFS
        ENDIF
        IF(MYPROC.EQ.1.AND.INUM.GE.NUMRFS) THEN

!           5.2   TIME TO DELETE THE OLDEST SET


          ITEMP=99
          OPEN (ITEMP,FILE=CIOSPRF(1:I1)//CRFTIME(N1RFS))
          CLOSE(ITEMP,STATUS='DELETE')
          OPEN (ITEMP,FILE=CIOTMRF(1:I2)//CRFTIME(N1RFS))
          CLOSE(ITEMP,STATUS='DELETE')
          OPEN (ITEMP,FILE=CIOSURF(1:I3)//CRFTIME(N1RFS))
          CLOSE(ITEMP,STATUS='DELETE')
          IF(LGPUA) THEN
            OPEN (ITEMP,FILE=CIOGUARF(1:I4)//CRFTIME(N1RFS))
            CLOSE(ITEMP,STATUS='DELETE')
          ENDIF
          IF(LCUMFU) THEN
            OPEN (ITEMP,FILE=CIOFURF(1:I5)//CRFTIME(N1RFS))
            CLOSE(ITEMP,STATUS='DELETE')
          ENDIF
          IF(LXFU) THEN
            OPEN (ITEMP,FILE=CIOXURF(1:I6)//CRFTIME(N1RFS))
            CLOSE(ITEMP,STATUS='DELETE')
          ENDIF
          IF(LSDDH ) THEN
            OPEN (ITEMP,FILE=CIODDHRF(1:I7)//CRFTIME(N1RFS))
            CLOSE(ITEMP,STATUS='DELETE')
          ENDIF
          IF(N1RFS.EQ.JPNRF) THEN
            N1RFS=1
          ELSE
            N1RFS=N1RFS+1
          ENDIF

        ENDIF

!           5.3   ADJUST CIRCULAR BUFFER


        CRFTIME(N2RFS)=CTIME
        IF(N2RFS.EQ.JPNRF) THEN
          N2RFS=1
        ELSE
          N2RFS=N2RFS+1
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE WRRESF
