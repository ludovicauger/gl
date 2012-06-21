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
     &            NANEVARS ,ANEBUF   ,NSTAANEB
      USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBQ   ,FCEBUF   ,NSTAFCEB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMMP    , ONLY : MYPROC
      USE YOMCST   , ONLY : RPI      ,RG

      implicit logical (l)
      PARAMETER (JPMAXLAT=500,JPMAXLEV=100,JPMAXVAR=20)

      CHARACTER (16) :: climfile='stdev_of_climate'
      INTEGER IDATE, ITIME, INROWS, INVARS, ILEVTYP
      INTEGER ILONE(JPMAXLAT)
      INTEGER IFIELDS(JPMAXVAR), INLEVS(JPMAXVAR)
      INTEGER, DIMENSION(NANEVARS) :: icodes
      REAL ZLATE(JPMAXLAT), ZLON0E(JPMAXLAT), ZPFIELD(NBDYSZ)
      REAL ZA(JPMAXLEV,JPMAXVAR), ZB(JPMAXLEV,JPMAXVAR)
      REAL, ALLOCATABLE :: ZEGRID(:,:), ZIGRID(:,:), ZPRSFI(:,:)
      REAL, ALLOCATABLE :: ZVALH(:,:), ZVALM(:,:)
      REAL, ALLOCATABLE :: ZPRSHO(:,:), ZPRSFO(:,:)
      REAL, ALLOCATABLE :: ZLATM(:), ZLONM(:)
      REAL zane(NPROMA,NOANEF),zfce(NPROMA,NOFCEF)
      REAL ,DIMENSION(10) ::ZXT=(/
     &     0.667,0.714,0.833,1.00,1.00,1.00,1.00,1.00,1.00,1.00/)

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

      icodes(1+ NANEBU /NFLEVG) = 131
      icodes(1+ NANEBV /NFLEVG) = 131
      icodes(1+ NANEBZ /NFLEVG) = 156
      icodes(1+ NANEBQ /NFLEVG) = 133
      icodes(1+ NANEBT /NFLEVG) = 130
      icodes(1+ NANEBVO/NFLEVG) = 138
      icodes(1+ NANEBO3/NFLEVG) = 203
      if (NLOSP.eq.0) then
        icodes(1+ NANEBSP/NFLEVG)=152
      else
        icodes(1+ NANEBSP/NFLEVG)=134
      endif

      if (LIOANE) then
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        call MIOBUFR (NIOANE,idum,zdum,zdum,idum)
        call MIOSREC (NIOANE,ireads,0,imaxrexcs,0,0)
      endif

      IF(LIOFCE) THEN
        imaxrecs=NDGEN-NDGSA+1
        ireads=0
        idum=1
        call MIOBUFR (NIOFCE,idum,zdum,zdum,idum)
        call MIOSREC (NIOFCE,ireads,0,imaxrecs,0,0)
      endif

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

!---   Increase climatological errors in the tropics

        IF (LFACHRO) THEN
          IOFF = 0
          DO JVAR=1,INVARS
            DO JLEV=1,INLEVS(JVAR)
              IOFF = IOFF+1
              IF (IFIELDS(JVAR).NE.133) THEN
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
          DO  JLAT=1,NDGL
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

      if (LMESSP) then
        ALLOCATE (ZVALM (NPROMA,NFLEVG))
        ALLOCATE (ZPRSFO(NPROMA,NFLEVG))
        ALLOCATE (ZPRSHO(NPROMA,0:NFLEVG))

        ipct=1
        MESSP_LOOP : do jkglo=1,NGPTOT,NPROMA
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
          istc=1
          iendc=min(NPROMA,NGPTOT-jkglo+1)
          call SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                 NLENFCEB,NSTAFCEB(ipct),jkglo,LIOFCE,
     &                 istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

          MESSP_VAR_LOOP : do jvar=1,NANEVARS-1
            ioff = (jvar-1)*NFLEVG

            if (ioff.ne.NANEBU .and. ioff.ne.NANEBV .and.
     &          ioff.ne.NANEBZ .and. ioff.ne.NANEBQ .and.
     &          ioff.ne.NANEBT .and. ioff.ne.NANEBVO.and.
     &          ioff.ne.NANEBO3) then
              write (NULOUT,*) 'ERROR: ioff.eq.',ioff,' in estsig'
              call ABOR1 ('ESTSIG: unrecognized ioff')
            endif

            IFLDOFF = -1
            DO JJ=1,INVARS
              IF (IFIELDS(JJ).eq.icodes(jvar)) then
                IFLDOFF = SUM(INLEVS(1:JJ-1))
                IVAR    = JJ
                EXIT
              ENDIF
            ENDDO

!--- if the field has been provided, interpolate it in the vertical

            IF (IFLDOFF.GE.0) THEN

              IF (NLOSP.EQ.1) THEN
                DO JK=ISTC,IENDC
                  ZPRSHO(JK,NFLEVG)=     ZPFIELD(JKGLO-1+JK)
                ENDDO
              ELSE
                DO JK=ISTC,IENDC
                  ZPRSHO(JK,NFLEVG)= EXP(ZPFIELD(JKGLO-1+JK))
                ENDDO
              ENDIF

              CALL GPPRE(NPROMA,ISTC,IENDC,NFLEVG,VAH,VBH,
     &                   ZPRSHO,ZPRSFO)

              ALLOCATE (ZPRSFI(NPROMA,  INLEVS(IVAR)))
              ALLOCATE (ZVALH (NPROMA,0:INLEVS(IVAR)))

              DO JLEV=1,INLEVS(IVAR)
                DO JK=ISTC,IENDC
                  ZPRSFI(JK,JLEV) =  ZA(JLEV,IVAR)
     &                       + ZPRSHO(JK,NFLEVG)*ZB(JLEV,IVAR)
                  ZVALH (JK,JLEV) = ZIGRID(JKGLO-1+JK,JLEV+IFLDOFF)
                ENDDO
              ENDDO

              ZVALH(ISTC:IENDC,0) = ZVALH(ISTC:IENDC,1)

              IF (ISTC.NE.1) THEN
                WRITE (NULOUT,*) 'SUINFCE calls SUVIFCE with ISTC<>1'
                CALL ABOR1 ('SUINFCE calls SUVIFCE with ISTC.ne.1')
              ENDIF

              CALL SUVIFCE (ZVALH,ZPRSFI,NPROMA,IENDC-ISTC+1,
     &                      INLEVS(IVAR),ZVALM,ZPRSFO,NFLEVG)

              zvalm(ISTC:IENDC,:) = SQRT(2.0)*zvalm(ISTC:IENDC,:)

              IF (icodes(jvar).eq.156) then
                zvalm(ISTC:IENDC,:) = RG*zvalm(ISTC:IENDC,:)
              ENDIF

              DEALLOCATE (ZPRSFI)
              DEALLOCATE (ZVALH)

!--- if the field was not provided, use the default

            ELSE
              DO jlev=1,NFLEVG
                if (ioff.eq.NANEBU .or. ioff.eq.NANEBV) then
                  zvalm(ISTC:IENDC,jlev) = zlimfac*FCEMN(jlev,NFCEMU)
                else if (ioff.eq.NANEBZ) then
                  zvalm(ISTC:IENDC,jlev) = zlimfac*FCEMN(jlev,NFCEMZ)
                else if (ioff.eq.NANEBQ) then
                  zvalm(ISTC:IENDC,jlev) = zlimfac
     &                                    *zfce(ISTC:IENDC,jlev+NFCEBQ)
                else if (ioff.eq.NANEBT) then
                  zvalm(ISTC:IENDC,jlev) = zlimfac*FCEMN(jlev,NFCEMT)
                else if (ioff.eq.NANEBVO) then
                  zvalm(ISTC:IENDC,jlev) = zlimfac*FCEMN(jlev,NFCEMVO)
                else if (ioff.eq.NANEBO3) then
                  zvalm(ISTC:IENDC,jlev) = zlimfac*FCEMN(jlev,NFCEMO3)
                endif
              ENDDO
            ENDIF

!OCL NOVREC,VI(jk)
            do jk=istc,iendc
              do jlev=1,NFLEVG
                if (ioff.eq.NANEBU .or. ioff.eq.NANEBV) then
                  zsigmod = zmodfac * FCEMN(jlev,NFCEMU)
                else if (ioff.eq.NANEBZ) then
                  zsigmod = zmodfac * FCEMN(jlev,NFCEMZ)
                else if (ioff.eq.NANEBQ) then
                  zsigmod = zmodfac * FCEMN(jlev,NFCEMQ)
                else if (ioff.eq.NANEBT) then
                  zsigmod = zmodfac * FCEMN(jlev,NFCEMT)
                else if (ioff.eq.NANEBVO) then
                  zsigmod = zmodfac * FCEMN(jlev,NFCEMVO)
                else if (ioff.eq.NANEBO3) then
                  zsigmod = zmodfac * FCEMN(jlev,NFCEMO3)
                endif

                zsiglim = zvalm(jk,jlev)
                zsigmod = MIN (zsiglim/zdt,zsigmod)

                zpres   = 0.5*( VAH(jlev-1) + SIPR*VBH(jlev-1)
     &                         +VAH(jlev  ) + SIPR*VBH(jlev  ))
                zsd = sqrt(max(0.0,zane(jk,jlev+ioff)))
                zsd =  zsiglim
     &               - MAX(0. , (zsiglim  + zsigmod/zgrow)
     &                         /( 1. - (zsd + zsigmod/zgrow)
     &                                *exp((zgrow+zsigmod/zsiglim)*zdt)
     &                                /(zsd - zsiglim) ) )

                zane(jk,jlev+ioff) = zsd*zsd
              enddo
            enddo
          enddo MESSP_VAR_LOOP

          jvar=NANEVARS
          IFLDOFF = -1
          DO JJ=1,INVARS
            IF (IFIELDS(JJ).eq.icodes(jvar)) then
              IFLDOFF = SUM(INLEVS(1:JJ-1))
              EXIT
            ENDIF
          ENDDO

          do jk=istc,iendc
            IF (IFLDOFF.GE.0) THEN
              zsiglim = ZIGRID(JKGLO-1+JK,1+IFLDOFF)
            ELSE
              zsiglim = zlimfac * FCEMNP
            ENDIF
            zsigmod = zmodfac * FCEMNP
            zsigmod = MIN (zsiglim/zdt,zsigmod)
            zsd = sqrt(max(0.0,zane(jk,1+NANEBSP)))

            zsd =  zsiglim
     &           - MAX (0. , (zsiglim  + zsigmod/zgrow)
     &                      /( 1. - (zsd + zsigmod/zgrow)
     &                             *exp((zgrow+zsigmod/zsiglim)*zdt)
     &                             /(zsd - zsiglim) ) )

            zane(jk,1+NANEBSP) = zsd*zsd
          enddo
          call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                 NLENANEB,NSTAANEB(ipct),jkglo,LIOANE,
     &                 istc,iendc,NPCKFANE,NEXPBANE,zane)
        enddo MESSP_LOOP

      else
        ALLOCATE (ZVALM (NDLON,NFLEVG))
        ALLOCATE (ZPRSFO(NDLON,NFLEVG))
        ALLOCATE (ZPRSHO(NDLON,0:NFLEVG))

        SHMEM_LOOP : do jjpct=NDGSA,NSLBR
          if (NSLBCT(3,jjpct).eq.1) then
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            call SC2RDG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
            istrow  = max(1,NSLBCT(1,jjpct))
            iendrow = min(NDGL,NSLBCT(2,jjpct))
            ipct    = jjpct
            istc    = NCIST(istrow)
            iendc   = NCIEND(iendrow)
            call SC2RDG (NPROMA,ipct,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &                   NLENFCEB,NSTAFCEB(ipct),1,LIOFCE,
     &                   istc,iendc,NPCKFFCE,NEXPBFCE,zfce)

            SHMEM_VAR_LOOP : do jvar=1,NANEVARS-1
              ioff = (jvar-1)*NFLEVG

              if (ioff.ne.NANEBU .and. ioff.ne.NANEBV .and.
     &            ioff.ne.NANEBZ .and. ioff.ne.NANEBQ .and.
     &            ioff.ne.NANEBT .and. ioff.ne.NANEBVO.and.
     &            ioff.ne.NANEBO3) then
                write (NULOUT,*) 'ERROR: ioff.eq.',ioff,' in estsig'
                call ABOR1 ('ESTSIG: unrecognized ioff')
              endif

              IFLDOFF=-1
              DO JJ=1,INVARS
                IF (IFIELDS(JJ).eq.icodes(jvar)) then
                  IFLDOFF = SUM(INLEVS(1:JJ-1))
                  IVAR    = JJ
                  EXIT
                ENDIF
              ENDDO

              SHMEM_LAT_LOOP : do jlat=istrow,iendrow
                ilon=NLOEN(jlat)
                irof=NSTABUF(jlat)

!--- if the field has been provided, interpolate it in the vertical

                IF (IFLDOFF.GE.0) THEN
                  IF (NLOSP.EQ.1) THEN
                    DO JLON=1,ILON
                      ZPRSHO(JLON,NFLEVG)=    ZPFIELD(JLON+NSTAGP(JLAT))
                    ENDDO
                  ELSE
                    DO JLON=1,ILON
                      ZPRSHO(JLON,NFLEVG)=EXP(ZPFIELD(JLON+
     &                 NSTAGP(JLAT)))
                    ENDDO
                  ENDIF

                  CALL GPPRE(NDLON,1,ILON,NFLEVG,VAH,VBH,ZPRSHO,ZPRSFO)

                  ALLOCATE (ZPRSFI(NPROMA,  INLEVS(IVAR)))
                  ALLOCATE (ZVALH (NPROMA,0:INLEVS(IVAR)))

                  ILATOFF = SUM(NLOEN(1:JLAT-1))
                  DO JLEV=1,INLEVS(IVAR)
                    DO JLON=1,ILON
                      ZPRSFI(JLON,JLEV) = ZA(JLEV,IVAR)
     &                           + ZPRSHO(JLON,NFLEVG)*ZB(JLEV,IVAR)
                      ZVALH(JLON,JLEV) =
     &                             ZIGRID(JLON+ILATOFF,JLEV+IFLDOFF)
                    ENDDO
                  ENDDO

                  ZVALH(:,0) = ZVALH(:,1)

                  CALL SUVIFCE (ZVALH,ZPRSFI,NDLON,ILON,INLEVS(IVAR),
     &                          ZVALM,ZPRSFO,NFLEVG)

                  zvalm(:,:) = SQRT(2.0)*zvalm(:,:)

                  IF (icodes(jvar).eq.156) then
                    zvalm(:,:) = RG*zvalm(:,:)
                  ENDIF

                  DEALLOCATE (ZPRSFI)
                  DEALLOCATE (ZVALH)

!--- if the field was not provided, use the default

                ELSE
                  DO jlev=1,NFLEVG
                    if (ioff.eq.NANEBU .or. ioff.eq.NANEBV) then
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMU)
                    else if (ioff.eq.NANEBZ) then
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMZ)
                    else if (ioff.eq.NANEBQ) then
                      zvalm(:,jlev) =
     &                  zlimfac*zfce(irof+1:irof+ilon,jlev+NFCEBQ)
                    else if (ioff.eq.NANEBT) then
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMT)
                    else if (ioff.eq.NANEBVO) then
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMVO)
                    else if (ioff.eq.NANEBO3) then
                      zvalm(:,jlev) = zlimfac*FCEMN(jlev,NFCEMO3)
                    endif
                  ENDDO
                ENDIF

!OCL NOVREC,VI(jlon)
                do jlon=1,ilon
                  irof = irof+1
                  do jlev=1,NFLEVG
                    if (ioff.eq.NANEBU .or. ioff.eq.NANEBV) then
                      zsigmod = zmodfac * FCEMN(jlev,NFCEMU)
                    else if (ioff.eq.NANEBZ) then
                      zsigmod = zmodfac * FCEMN(jlev,NFCEMZ)
                    else if (ioff.eq.NANEBQ) then
                      zsigmod = zmodfac * FCEMN(jlev,NFCEMQ)
                    else if (ioff.eq.NANEBT) then
                      zsigmod = zmodfac * FCEMN(jlev,NFCEMT)
                    else if (ioff.eq.NANEBVO) then
                      zsigmod = zmodfac * FCEMN(jlev,NFCEMVO)
                    else if (ioff.eq.NANEBO3) then
                      zsigmod = zmodfac * FCEMN(jlev,NFCEMO3)
                    endif

                    zsiglim = zvalm(irof,jlev)
                    zsigmod = MIN (zsiglim/zdt,zsigmod)

                    zpres   = 0.5*( VAH(jlev-1) + SIPR*VBH(jlev-1)
     &                             +VAH(jlev  ) + SIPR*VBH(jlev  ))
                    zsd = sqrt(max(0.0,zane(irof,jlev+ioff)))
                    zsd =  zsiglim
     &                   - MAX( 0. ,
     &                          (zsiglim  + zsigmod/zgrow)
     &                         /( 1. - (zsd + zsigmod/zgrow)
     &                                *exp((zgrow+zsigmod/zsiglim)*zdt)
     &                                /(zsd - zsiglim) ) )

                    zane(irof,jlev+ioff) = zsd*zsd
                  enddo
                enddo
              enddo SHMEM_LAT_LOOP
            enddo SHMEM_VAR_LOOP

            jvar = NANEVARS
            IFLDOFF=-1
            DO JJ=1,INVARS
              IF (IFIELDS(JJ).eq.icodes(jvar)) then
                IFLDOFF = SUM(INLEVS(1:JJ-1))
                EXIT
              ENDIF
            ENDDO

            ioff = (jvar-1)*NFLEVG

            do jlat=istrow,iendrow
              ilon=NLOEN(jlat)
              irof=NSTABUF(jlat)
              do jlon=1,ilon
                irof = irof+1

                IF (IFLDOFF.GE.0) THEN
                  zsiglim = SQRT(2.0)*ZIGRID(irof,1+IFLDOFF)
                ELSE
                  zsiglim = zlimfac * FCEMNP
                ENDIF
                zsigmod = zmodfac * FCEMNP
                zsigmod = MIN (zsiglim/zdt,zsigmod)
                zsd = sqrt(max(0.0,zane(irof,1+NANEBSP)))

                zsd =  zsiglim
     &               - MAX( 0. , (zsiglim  + zsigmod/zgrow)
     &                          /( 1. - (zsd + zsigmod/zgrow)
     &                                 *exp((zgrow+zsigmod/zsiglim)*zdt)
     &                                 /(zsd - zsiglim) ) )

                zane(irof,1+NANEBSP) = zsd*zsd
              enddo
              zane(NSTABUF(jlat)       ,:)= zane(NSTABUF(jlat)+ilon,:)
              zane(NSTABUF(jlat)+ilon+1,:)= zane(NSTABUF(jlat)+   1,:)
              zane(NSTABUF(jlat)+ilon+2,:)= zane(NSTABUF(jlat)+   2,:)
            enddo

            call SC2WRG (NPROMA,ipct,NOANEF,NIOANE,NDGSA,ANEBUF,
     &                   NLENANEB,NSTAANEB(ipct),1,LIOANE,
     &                   istc,iendc,NPCKFANE,NEXPBANE,zane)
          endif
        enddo SHMEM_LOOP

      endif

      return
      end
