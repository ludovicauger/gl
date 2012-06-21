      subroutine estsig

!*** *ESTSIG*

!   Purpose.
!   --------
!      To estimate the standard deviations of forecast error from
!      the standard deviations of analysis error. The error growth
!      model is that recommended by Savijarvi, 1995. Specifically,
!      de/dt = (a*e+s)(1-e/emax), where e is standard deviation.

!   Interface.
!   ----------

!      CALL ESTSIG

!   Externals.
!   ----------

!      MIO routines  INQGRIB   READGRIB   COMMFCE1    COMMFCE2
!      SUHIFCE       SPEREESM  SC2RDG     SC2WRG      GPPRE
!      SUVIFCE

!   Reference.
!   ----------
!      RD Tech Memo 220.
!      Savijarvi, Monthly Weather Review, Dec 1995, pp212...

!   Author.
!   -------
!      Mike Fisher *ECMWF*

!   Modifications.
!   --------------
!      Original   95-11-21
!      L. Isaksen 96-05-05 Adapted for Message Passing
!      M. Fisher  96-07-11 Modified error growth model for Q
!      M. Fisher  96-10-08 Spatially varying asymptotic std deviations
!      E. Holm    98-01-12 Included ozone
!      E.Andersson98-06-18 Bg errors for radiances and tcw.
!      E.Andersson98-08-10 Correct SQRT(2.0) factor on Ps, MESSP-loop
!      Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!          - removal of argument .FALSE. in 'CALL SPEREESM'.

!-----------------------------------------------------------------------


      USE YOMCT0   , ONLY : LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDLON    ,
     &            NFLEVG   ,NPROMA
      USE YOMSP    , ONLY : SP7SP
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMLEG   , ONLY : RMU
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,VBH      ,VAH      ,
     &            NGPTOT   ,NBDYSZ
      USE YOMVAR   , ONLY : NOANEF   ,NIOANE   ,NPCKFANE ,NEXPBANE ,
     &            NFGFCLEN ,LIOANE
      USE YOMJG    , ONLY : LIOFCE   ,LFACHRO  ,LCLMSFCE ,NFCEMVO  ,
     &            NFCEMU   ,NFCEMZ   ,NFCEMQ   ,NFCEMT   ,NFCEMO3  ,
     &            FCEMN    ,NIOFCE   ,NOFCEF   ,NPCKFFCE ,NEXPBFCE ,
     &            FCEMNP
      USE YOMDYN   , ONLY : NLOSP    ,SIPR
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMANEB  , ONLY : NLENANEB ,NANEBU   ,NANEBV   ,NANEBZ   ,
     &            NANEBQ   ,NANEBT   ,NANEBVO  ,NANEBO3  ,NANEBSP  ,
     &            NANEBRAD ,NANEBTCW ,NANEVARS ,ANEBUF   ,NSTAANEB ,
     &            NANEBRH2 ,NANEBU10 ,NANEBV10 ,NANEBT2  ,NANEBTO3 ,
     &            NANERADS
      USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBQ   ,FCEBUF   ,NSTAFCEB
      USE YOMLUN   , ONLY : NULERR
      USE YOMMP    , ONLY : MYPROC
      USE YOMCST   , ONLY : RPI      ,RG
      USE YOMGRB   , ONLY : NGRBLNSP ,NGRBSP   ,NGRBT    ,NGRBU    ,
     &            NGRBVO   ,NGRBGH   ,NGRBQ    ,NGRBTBT  ,NGRBO3   ,
     &            NGRBTCWV ,NGRBR    ,NGRB10U  ,NGRB10V  ,NGRBTCO3 ,
     &            NGRB2T

      IMPLICIT NONE
      INTEGER, PARAMETER :: JPMAXLAT=500,JPMAXLEV=100,JPMAXVAR=20

      CHARACTER (16) :: climfile='stdev_of_climate'
      INTEGER IDATE, ITIME, INROWS, INVARS, ILEVTYP
      INTEGER ILONE(JPMAXLAT)
      INTEGER IFIELDS(JPMAXVAR), INLEVS(JPMAXVAR)
      REAL ZLATE(JPMAXLAT), ZLON0E(JPMAXLAT), ZPFIELD(NBDYSZ)
      REAL ZA(JPMAXLEV,JPMAXVAR), ZB(JPMAXLEV,JPMAXVAR)
      REAL, ALLOCATABLE :: ZEGRID(:,:), ZIGRID(:,:), ZPRSFI(:,:)
      REAL, ALLOCATABLE :: ZVALH(:,:), ZVALM(:,:)
      REAL, ALLOCATABLE :: ZPRSHO(:,:), ZPRSFO(:,:)
      REAL, ALLOCATABLE :: ZLATM(:), ZLONM(:)
      REAL zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)
      REAL ,DIMENSION(10) ::ZXT=(/
     &     0.667,0.714,0.833,1.00,1.00,1.00,1.00,1.00,1.00,1.00/)
      INTEGER, PARAMETER :: JPVARS=15
      INTEGER, DIMENSION(JPVARS) :: ioff_l,icodes
      INTEGER imaxrecs,ireads,idum,imaxrexcs
     &       ,IOMASTER,INPTE,INFLDS,IOFF,I,ILAT,IX,INPTM
     &       ,ipct,istc,iendc,ilevx,IFLDOFF,IVAR
     &       ,istrow,iendrow,ilon,irof
     &       ,JVAR,JLEV,JLAT,JLON,J,jkglo,JJ,JK,jjpct
      REAL zgrow,zdt,zlimfac,zmodfac,zdum
     &    ,ZLAT,Z10DEG,ZDX,ZFACHR,zsigmod,zsigmodV,zsiglim,zsd
      LOGICAL LLRAD,LLSLVAR,LLOBSV

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "inqgrib.h"
#include "readgrib.h"
      END INTERFACE

!--- zgrow   = error growth rate time constant (per day) and
!--- zdt     = time between analysis cycles (days)
!--- zlimfac : forecast error asymptotes to zlimfac*FCEMN(jlev,jvar)
!--- zmodfac : model error contributes zmodfac*FCEMN(jlev,jvar) per day

      zgrow     =  0.4
      zdt       =  NFGFCLEN/24.0
      zlimfac   = 10.0
      zmodfac   =  0.1

      ioff_l=(/NANEBSP,NANEBT,NANEBU,NANEBV,NANEBVO
     &        ,NANEBZ,NANEBQ,NANEBO3,NANEBTO3,NANEBRAD,NANEBTCW
     &        ,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/)
      icodes=(/NGRBSP,NGRBT,NGRBU,NGRBU,NGRBVO
     &        ,NGRBGH,NGRBQ,NGRBO3,NGRBTCO3,NGRBTBT,NGRBTCWV
     &        ,NGRBR,NGRB10U,NGRB10U,NGRB2T/)
      IF (NLOSP.eq.0) THEN
        icodes(1)=NGRBLNSP
      ENDIF

      IF (LIOANE) THEN
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        CALL MIOBUFR (NIOANE,idum,zdum,zdum,idum)
        CALL MIOSREC (NIOANE,ireads,0,imaxrexcs,0,0)
      ENDIF

      IF(LIOFCE) THEN
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        CALL MIOBUFR (NIOFCE,idum,zdum,zdum,idum)
        CALL MIOSREC (NIOFCE,ireads,0,imaxrecs,0,0)
      ENDIF

!--- read climatological variances

      IF (.NOT.LCLMSFCE) THEN
        INVARS=0
      ELSE
        IOMASTER=1
        IF (MYPROC.EQ.IOMASTER) THEN
!         1.    Determine the forecast grid parameters

          CALL INQGRIB(CLIMFILE,IDATE,ITIME,INROWS,ILONE,ZLON0E,ZLATE,
     &                 INVARS,IFIELDS,ILEVTYP,INLEVS,ZA,ZB)

        ENDIF
        CALL COMMFCE1(IDATE,ITIME,INROWS,INVARS,ILEVTYP,ILONE,IFIELDS,
     &                INLEVS,ZLON0E,ZLATE,ZA,ZB,JPMAXLAT,JPMAXVAR,
     &                JPMAXLEV)

        INPTE = SUM(ILONE(1:INROWS))
        INFLDS = SUM(INLEVS(1:INVARS))

        ALLOCATE (ZEGRID(INPTE,INFLDS))

        IF (MYPROC.EQ.IOMASTER) THEN
          CALL READGRIB(CLIMFILE,INVARS,IFIELDS,INLEVS,ZA,ZB,ZEGRID)
        ENDIF
        CALL COMMFCE2(ZEGRID,INPTE,INFLDS)

!---   Construct std of difference of two fields.
        ZEGRID(:,:)=SQRT(2.0)*ZEGRID(:,:)

!---   Increase climatological errors in the tropics

        IF (LFACHRO) THEN
          IOFF = 0
          DO JVAR=1,INVARS
            DO JLEV=1,INLEVS(JVAR)
              IOFF = IOFF+1
              IF (IFIELDS(JVAR).NE.NGRBQ) THEN
                I = 0
                DO JLAT=1,INROWS
                  ZLAT=ABS(ZLATE(JLAT))
                  Z10DEG=RPI/18.
                  ILAT=INT(ZLAT/Z10DEG)
                  IX=ILAT+1
                  ZDX=ZLAT/Z10DEG-ILAT
                  ZFACHR=ZXT(6)/( ZXT(IX)+ZDX*(ZXT(IX+1)-ZXT(IX)) )

                  DO JLON=1,ILONE(JLAT)
                    I = I+1
                    ZEGRID(I,IOFF) = ZEGRID(I,IOFF)*ZFACHR
                  ENDDO
                ENDDO
              ENDIF
            ENDDO
          ENDDO
        ENDIF

!--- interpolate in the horizontal

        IF (LMESSP) THEN
          INPTM = NGPTOT
        ELSE
          INPTM = SUM(NLOEN(1:NDGL))
        ENDIF

        ALLOCATE (ZLATM(INPTM),ZLONM(INPTM),ZIGRID(INPTM,INFLDS))

        IF (LMESSP) THEN
          DO J=1,NGPTOT
            ZLONM(J)=GELAM(J)
            ZLATM(J)=GELAT(J)
          ENDDO
        ELSE
          J=0
          DO JLAT=1,NDGL
            DO JLON=1,NLOEN(JLAT)
              J = J+1
              ZLONM(J) = REAL(JLON-1)*2.*RPI/REAL(NLOEN(JLAT))
              ZLATM(J) = ASIN(RMU(JLAT))
            ENDDO
          ENDDO
        ENDIF

        CALL SUHIFCE(ZLON0E,ZLATE,INROWS,ILONE,ZLONM,ZLATM,INPTM,
     &               INPTE,INFLDS,ZEGRID,ZIGRID)

        DEALLOCATE (ZEGRID,ZLONM,ZLATM)

!--- transform background surface pressure to gridpoint space

        CALL SPEREESM(1,1,SP7SP,ZPFIELD)
      ENDIF

!--- apply error growth model to standard deviations of analysis error

      IF (LMESSP) THEN
        ALLOCATE (ZVALM (NPROMA,NFLEVG))
        ALLOCATE (ZPRSFO(NPROMA,NFLEVG))
        ALLOCATE (ZPRSHO(NPROMA,0:NFLEVG))

        ipct=1
        MESSP_LOOP : DO jkglo=1,NGPTOT,NPROMA
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          CALL SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          CALL SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                 NLENFCEB,NSTAFCEB(ipct),jkglo,LIOFCE,
     &                 istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

          MESSP_VAR_LOOP : DO jvar=1,JPVARS
            ioff = ioff_l(jvar)
!--- Not allocated variables are characterized by negative offset.
            IF (ioff.lt.0) CYCLE MESSP_VAR_LOOP

!--- Single level variables, ps and tcw.
            LLSLVAR=ANY(ioff.eq.(/NANEBSP,NANEBTCW,NANEBTO3
     &              ,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))
            LLRAD=ioff.eq.NANEBRAD
            LLOBSV=ANY(ioff.eq.(/NANEBRAD,NANEBTCW,NANEBTO3
     &              ,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))

!--- Set number of levels/channels.
            IF (LLRAD) THEN
              ilevx=NANERADS
            ELSE IF(LLSLVAR) THEN
              ilevx=1
            ELSE
              ilevx=NFLEVG
            ENDIF

            IFLDOFF = -1
            DO JJ=1,INVARS
              IF (IFIELDS(JJ).eq.icodes(jvar)) THEN
                IFLDOFF = SUM(INLEVS(1:JJ-1))
                IVAR    = JJ
                EXIT
              ENDIF
            ENDDO

!--- if the field has been provided, interpolate it in the vertical
!--- Radiances and single level fields can just be copied.

            IF (IFLDOFF.GE.0) THEN

!--- Radiances and single lev fields without vertical interpolation.
              IF(LLRAD .OR. LLSLVAR) THEN
                IF(INLEVS(ivar).NE.ilevx) THEN
                  WRITE(NULERR,*) ' ESTSIG: ioff,jvar,icodes(jvar)'
     &                      ,ioff,jvar,icodes(jvar),INLEVS(ivar),ilevx
                  CALL ABOR1('ESTSIG: INLEVS(IVAR).NE.ilevx')
                ENDIF
                DO JLEV=1,ilevx
                  DO JK=istc,iendc
                    zvalm(JK,JLEV) = ZIGRID(JKGLO-1+JK,JLEV+IFLDOFF)
                  ENDDO
                ENDDO
              ELSE
                DO JK=istc,iendc
                  IF (NLOSP.EQ.1) THEN
                    ZPRSHO(JK,NFLEVG)=     ZPFIELD(JKGLO-1+JK)
                  ELSE
                    ZPRSHO(JK,NFLEVG)= EXP(ZPFIELD(JKGLO-1+JK))
                  ENDIF
                ENDDO

                CALL GPPRE(NPROMA,istc,iendc,NFLEVG,VAH,VBH,
     &                     ZPRSHO,ZPRSFO)

                ALLOCATE (ZPRSFI(NPROMA,  INLEVS(IVAR)))
                ALLOCATE (ZVALH (NPROMA,0:INLEVS(IVAR)))
  
                DO JLEV=1,INLEVS(IVAR)
                  DO JK=istc,iendc
                    ZPRSFI(JK,JLEV) =  ZA(JLEV,IVAR)
     &                         + ZPRSHO(JK,NFLEVG)*ZB(JLEV,IVAR)
                    ZVALH (JK,JLEV) = ZIGRID(JKGLO-1+JK,JLEV+IFLDOFF)
                  ENDDO
                ENDDO

                ZVALH(istc:iendc,0) = ZVALH(istc:iendc,1)

                IF (istc.NE.1) THEN
                  WRITE (NULERR,*) 'SUINFCE calls SUVIFCE with istc<>1'
                  CALL ABOR1 ('SUINFCE calls SUVIFCE with istc.ne.1')
                ENDIF

                CALL SUVIFCE (ZVALH,ZPRSFI,NPROMA,iendc-istc+1,
     &                        INLEVS(IVAR),ZVALM,ZPRSFO,NFLEVG)

                IF (icodes(jvar).eq.NGRBGH) THEN
                  zvalm(istc:iendc,:) = RG*zvalm(istc:iendc,:)
                ENDIF

                DEALLOCATE (ZPRSFI)
                DEALLOCATE (ZVALH)
              ENDIF

!--- if the field was not provided, use the default

            ELSE
              DO jlev=1,ilevx
                IF (ioff.eq.NANEBU .or. ioff.eq.NANEBV) THEN
                  zvalm(istc:iendc,jlev) = zlimfac*FCEMN(jlev,NFCEMU)
                ELSEIF(ioff.eq.NANEBZ) THEN
                  zvalm(istc:iendc,jlev) = zlimfac*FCEMN(jlev,NFCEMZ)
                ELSEIF(ioff.eq.NANEBQ) THEN
                  zvalm(istc:iendc,jlev) = zlimfac
     &                                    *zfce(istc:iendc,jlev+NFCEBQ)
                ELSEIF(ioff.eq.NANEBT) THEN
                  zvalm(istc:iendc,jlev) = zlimfac*FCEMN(jlev,NFCEMT)
                ELSEIF(ioff.eq.NANEBVO) THEN
                  zvalm(istc:iendc,jlev) = zlimfac*FCEMN(jlev,NFCEMVO)
                ELSEIF(ioff.eq.NANEBO3) THEN
                  zvalm(istc:iendc,jlev) = zlimfac*FCEMN(jlev,NFCEMO3)
                ELSEIF(LLOBSV) THEN
! The climate variance is not known for some fields.
! We then simply set it large compared to zane, i.e. no assymtote.
                  WHERE(zane(istc:iendc,jlev+ioff).le.0.)
                    zvalm(istc:iendc,jlev)=100.
                  ELSEWHERE
                    zvalm(istc:iendc,jlev)=
     &                 100.*sqrt(zane(istc:iendc,jlev+ioff))
                  ENDWHERE
                ELSEIF(ioff.eq.NANEBSP) THEN
                  zvalm(istc:iendc,jlev) = zlimfac*FCEMNP
                ENDIF
              ENDDO
            ENDIF

            DO jlev=1,ilevx
              IF (ioff.eq.NANEBU .or. ioff.eq.NANEBV) THEN
                zsigmodV = zmodfac * FCEMN(jlev,NFCEMU)
              ELSEIF(ioff.eq.NANEBZ) THEN
                zsigmodV = zmodfac * FCEMN(jlev,NFCEMZ)
              ELSEIF(ioff.eq.NANEBQ) THEN
                zsigmodV = zmodfac * FCEMN(jlev,NFCEMQ)
              ELSEIF(ioff.eq.NANEBT) THEN
                zsigmodV = zmodfac * FCEMN(jlev,NFCEMT)
              ELSEIF(ioff.eq.NANEBVO) THEN
                zsigmodV = zmodfac * FCEMN(jlev,NFCEMVO)
              ELSEIF(ioff.eq.NANEBO3) THEN
                zsigmodV = zmodfac * FCEMN(jlev,NFCEMO3)
              ELSEIF(LLOBSV) THEN
                zsigmodV = 0.
              ELSEIF(ioff.eq.NANEBSP) THEN
                zsigmodV = zmodfac * FCEMNP
              ENDIF

              DO jk=istc,iendc
                zsiglim = zvalm(jk,jlev)
                zsigmod = MIN (zsiglim/zdt,zsigmodV)

                zsd = sqrt(max(0.0,zane(jk,jlev+ioff)))
                zsd =  zsiglim
     &               - MAX(0. , (zsiglim  + zsigmod/zgrow)
     &                         /( 1. - (zsd + zsigmod/zgrow)
     &                                *exp((zgrow+zsigmod/zsiglim)*zdt)
     &                                /(zsd - zsiglim) ) )

                zane(jk,jlev+ioff) = zsd*zsd
              ENDDO
            ENDDO
          ENDDO MESSP_VAR_LOOP

          CALL SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
        ENDDO MESSP_LOOP

      ELSE
        ALLOCATE (ZVALM (NDLON,NFLEVG))
        ALLOCATE (ZPRSFO(NDLON,NFLEVG))
        ALLOCATE (ZPRSHO(NDLON,0:NFLEVG))

        SHMEM_LOOP : DO jjpct=NDGSA,NSLBR
          IF (NSLBCT(3,jjpct).eq.1) THEN
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            CALL SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            CALL SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                   NLENFCEB,NSTAFCEB(ipct),1,LIOFCE,
     &                   istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

            SHMEM_VAR_LOOP : DO jvar=1,JPVARS
              ioff = ioff_l(jvar)
!--- Not allocated variables are characterized by negative offset.
              IF (ioff.lt.0) CYCLE SHMEM_VAR_LOOP

!--- Single level variables, ps and tcw.
              LLSLVAR=ANY(ioff.eq.(/NANEBSP,NANEBTCW,NANEBTO3
     &                ,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))
              LLRAD=ioff.eq.NANEBRAD
              LLOBSV=ANY(ioff.eq.(/NANEBRAD,NANEBTCW,NANEBTO3
     &                ,NANEBRH2,NANEBU10,NANEBV10,NANEBT2/))

!--- Set number of levels/channels.
              IF (LLRAD) THEN
                ilevx=NANERADS
              ELSE IF(LLSLVAR) THEN
                ilevx=1
              ELSE
                ilevx=NFLEVG
              ENDIF

              IFLDOFF=-1
              DO JJ=1,INVARS
                IF (IFIELDS(JJ).eq.icodes(jvar)) THEN
                  IFLDOFF = SUM(INLEVS(1:JJ-1))
                  IVAR    = JJ
                  EXIT
                ENDIF
              ENDDO

              SHMEM_LAT_LOOP : DO jlat=istrow,iendrow
                ilon=NLOEN(jlat)
                irof=NSTABUF(jlat)

!--- if the field has been provided, interpolate it in the vertical
!--- Radiances and single level fields can just be copied.

                IF (IFLDOFF.GE.0) THEN

!--- Radiances and single lev fields without vertical interpolation.
                  IF(LLRAD .OR. LLSLVAR) THEN
                    IF(INLEVS(ivar).NE.ilevx) THEN
                      WRITE(NULERR,*) ' ESTSIG: ioff,jvar,icodes(jvar)'
     &                      ,ioff,jvar,icodes(jvar),INLEVS(ivar),ilevx
                      CALL ABOR1('ESTSIG: INLEVS(IVAR).NE.ilevx')
                    ENDIF
                    DO JLEV=1,ilevx
                      DO JLON=1,ILON
                        zvalm(JLON,JLEV)=ZIGRID(JLON+irof,JLEV+IFLDOFF)
                      ENDDO
                    ENDDO
                  ELSE
                    IF (NLOSP.EQ.1) THEN
                      DO JLON=1,ILON
                        ZPRSHO(JLON,NFLEVG)=ZPFIELD(JLON+NSTAGP(JLAT))
                      ENDDO
                    ELSE
                      DO JLON=1,ILON
                        ZPRSHO(JLON,NFLEVG)=EXP(ZPFIELD(JLON+
     &                   NSTAGP(JLAT)))
                      ENDDO
                    ENDIF
  
                    CALL GPPRE(NDLON,1,ILON,NFLEVG
     &                        ,VAH,VBH,ZPRSHO,ZPRSFO)

                    ALLOCATE (ZPRSFI(NPROMA,  INLEVS(IVAR)))
                    ALLOCATE (ZVALH (NPROMA,0:INLEVS(IVAR)))

                    DO JLEV=1,INLEVS(IVAR)
                      DO JLON=1,ILON
                        ZPRSFI(JLON,JLEV) = ZA(JLEV,IVAR)
     &                             + ZPRSHO(JLON,NFLEVG)*ZB(JLEV,IVAR)
                        ZVALH(JLON,JLEV) =
     &                               ZIGRID(JLON+irof,JLEV+IFLDOFF)
                      ENDDO
                    ENDDO

                    ZVALH(:,0) = ZVALH(:,1)
                    CALL SUVIFCE (ZVALH,ZPRSFI,NDLON,ILON,INLEVS(IVAR),
     &                            ZVALM,ZPRSFO,NFLEVG)

                    IF (icodes(jvar).eq.NGRBGH) THEN
                      zvalm(:,:) = RG*zvalm(:,:)
                    ENDIF

                    DEALLOCATE (ZPRSFI)
                    DEALLOCATE (ZVALH)
                  ENDIF

!--- if the field was not provided, use the default

                ELSE
                  DO jlev=1,ilevx
                    IF (ioff.eq.NANEBU .or. ioff.eq.NANEBV) THEN
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMU)
                    ELSEIF(ioff.eq.NANEBZ) THEN
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMZ)
                    ELSEIF(ioff.eq.NANEBQ) THEN
                      zvalm(:,jlev) =
     &                  zlimfac*zfce(irof+1:irof+ilon,jlev+NFCEBQ)
                    ELSEIF(ioff.eq.NANEBT) THEN
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMT)
                    ELSEIF(ioff.eq.NANEBVO) THEN
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMVO)
                    ELSEIF(ioff.eq.NANEBO3) THEN
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMO3)
                    ELSEIF(LLOBSV) THEN
! The climate variance is not known for some fields.
! We then simply set it large compared to zane, i.e. no assymtote.
                      WHERE(zane(:,jlev+ioff).le.0.)
                        zvalm(:,jlev)=100.
                      ELSEWHERE
                        zvalm(:,jlev)=100.*sqrt(zane(:,jlev+ioff))
                      ENDWHERE
                    ELSEIF(ioff.eq.NANEBSP) THEN
                      zvalm(:,jlev) = zlimfac*FCEMNP
                    ENDIF
                  ENDDO
                ENDIF

                DO jlev=1,ilevx
                  IF (ioff.eq.NANEBU .or. ioff.eq.NANEBV) THEN
                    zsigmodV = zmodfac * FCEMN(jlev,NFCEMU)
                  ELSEIF(ioff.eq.NANEBZ) THEN
                    zsigmodV = zmodfac * FCEMN(jlev,NFCEMZ)
                  ELSEIF(ioff.eq.NANEBQ) THEN
                    zsigmodV = zmodfac * FCEMN(jlev,NFCEMQ)
                  ELSEIF(ioff.eq.NANEBT) THEN
                    zsigmodV = zmodfac * FCEMN(jlev,NFCEMT)
                  ELSEIF(ioff.eq.NANEBVO) THEN
                    zsigmodV = zmodfac * FCEMN(jlev,NFCEMVO)
                  ELSEIF(ioff.eq.NANEBO3) THEN
                    zsigmodV = zmodfac * FCEMN(jlev,NFCEMO3)
                  ELSEIF(LLOBSV) THEN
                    zsigmodV = 0.
                  ELSEIF(ioff.eq.NANEBSP) THEN
                    zsigmodV = zmodfac * FCEMNP
                  ENDIF

                  DO jlon=1,ilon
                    zsiglim = zvalm(irof+jlon,jlev)
                    zsigmod = MIN (zsiglim/zdt,zsigmodV)

                    zsd = sqrt(max(0.0,zane(irof+jlon,jlev+ioff)))
                    zsd =  zsiglim
     &                   - MAX( 0. ,
     &                          (zsiglim  + zsigmod/zgrow)
     &                         /( 1. - (zsd + zsigmod/zgrow)
     &                                *exp((zgrow+zsigmod/zsiglim)*zdt)
     &                                /(zsd - zsiglim) ) )

                    zane(irof+jlon,jlev+ioff) = zsd*zsd
                  ENDDO
                ENDDO
              ENDDO SHMEM_LAT_LOOP
            ENDDO SHMEM_VAR_LOOP

            DO jlat=istrow,iendrow
              ilon=NLOEN(jlat)
              irof=NSTABUF(jlat)
              zane(irof       ,:)= zane(irof+ilon,:)
              zane(irof+ilon+1,:)= zane(irof+   1,:)
              zane(irof+ilon+2,:)= zane(irof+   2,:)
            ENDDO

            CALL SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
          ENDIF
        ENDDO SHMEM_LOOP

      ENDIF

      return
      end
