      SUBROUTINE COVOIOB(KLON,KGL,KNOBS,POBLON,POBLAT,KOBVNM,KOBRA)

!**** *COVOIOB*  - Select obs for the local O.I. analysis

!     Purpose.
!     --------
!           run the Kalman filter in pseudo-operational mode

!**   Interface.
!     ----------
!        *CALL* *COVOIOB(KLON,KGL,KNOBS)

!     Explicit arguments :
!     --------------------
!        input: KLON,KGL (integer) grid coordinates of point to analyze
!        output: KNOBS number of selected observations
!                POBLON(NOBPAC),POBLAT(NOBPAC),KOBVNM(NOBPAC)=lon,lat and
!                      type of selected observations
!                KOBRA(NOBPAC)=index of selected obs

!     Implicit arguments :
!     --------------------
!        input : observation file
!                debugging switch LOIOB
!        output : sublist of selected obs according to NCMFLG flag

!     Method.
!     -------
!        1. Initializations
!        2. Scan the obs file for obs nearer than 2*RADINIT
!        3. Sort them in increasing distance in each quadrant
!        4. Mark as useful the NOBPAC nearest ones
!           (max NOBPAC/3 in each quadrant)
!        5. Prepare information for analysis and list them if requested

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-01-11 Francois Bouttier
!      Modified 95-03-01 by M.Hamrud (F90 re-write)
!      Modified 95-09-20 by H.Jarvinen (New CMA- file format)
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RPI      ,RA
      USE YOMGC    , ONLY : GELAM    ,GELAT
      USE YOMCVA   , ONLY : NOBPAC
      USE YOMKAL   , ONLY : RADINIT  ,LVERBAN  ,LOIOB
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT   ,MPROTP   ,MNBOTP
      USE YOMCOCTP , ONLY : NTEMP
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV   ,NCMLAT   ,
     &            NCMLON
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMFLG   ,NCMVAR
      USE YOMGEM   , ONLY : NSTAGP
      USE YOMANCS  , ONLY : RDEGREES

      IMPLICIT LOGICAL(L)
      INTEGER KLON,KGL,KNOBS,KOBVNM(NOBPAC),KOBRA(NOBPAC)
      REAL POBLON(NOBPAC),POBLAT(NOBPAC)
      INTEGER INEAR(NOBPAC,5),INNEAR
!      INEAR:information on nearby observations
!         INEAR(number of obs,1)=indloc     ,2)=indwag
!                            ,3)=int(dist)  ,4)=number of quadrant
!                            ,5)=index of obs
!      innear:number of nearby obs
#include "fcobs.h"

!*    1. Initializations
!        ---------------

      ZLO=GELAM(KLON+NSTAGP(KGL))
      ZLA=GELAT(KLON+NSTAGP(KGL))
      INNEAR=0
      INEALOC=1
      INEAWAG=2
      INEADIS=3
      INEAQUA=4
      INEARA=5
      INEAR(1,INEADIS)=40000000
      IOBQUAD=NOBPAC/3
      IF(IOBQUAD.LT.1) IOBQUAD=1
      ZDISMAX=RADINIT*2.
      IF (LOIOB) THEN
        WRITE(NULOUT,*) ' SELECTION OF THE NEAREST OBSERVATIONS:'
        WRITE(NULOUT,*) 'KLO=',KLON,' KGL=',KGL
        WRITE(NULOUT,*) ' point (',ZLO*RDEGREES,',',ZLA*RDEGREES,
     &  ') max:',NOBPAC,' per quadrant:',IOBQUAD,' max dist:',ZDISMAX
        CALL FLUSH(NULOUT)
      ENDIF

!*    2. Scan obs array for obs nearer than ZDISMAX
!        ------------------------------------------

      IF(MNBOTP(NTEMP).GT.0)THEN
        IRA=0
        DO JLOC=1,MNBOTP(NTEMP)
          IADLOC=MOBPNT(MPROTP(NTEMP)+JLOC)
          ZLOOB=ROBSAR(IADLOC+NCMLON)
          ZLAOB=ROBSAR(IADLOC+NCMLAT)
!            for trigonometry explanation see routine COVANG
          ZSLA=ZLAOB+ZLA
          ZDLA=ZLAOB-ZLA
          ZDLO=ZLOOB-ZLO
          ZCOSA=.5*(COS(ZDLA)*(COS(ZDLO)+1)+COS(ZSLA)*(COS(ZDLO)-1))
          ZCOSA=MIN(MAX(-1.,ZCOSA),1.)
!             distance (point,obs) on the sphere
          ZDIS=RA*ACOS(ZCOSA)
          ICMHLN = INTREA(ROBSAR(IADLOC+NCMHLN))
          ICMBLN = INTREA(ROBSAR(IADLOC+NCMBLN))
          DO JWAG=1,INTREA(ROBSAR(IADLOC+NCMNLV))
            IADWAG=IADLOC+ICMHLN+(JWAG-1)*ICMBLN
!         mark all obs as discarded (999) to prepare selection marking
            ROBSAR(IADWAG+NCMFLG)=REAINT(999)
!         put all potentially interesting obs in array INEAR
!            only z,U,V obs are selected
            IVNM=INTREA(ROBSAR(IADWAG+NCMVNM))
!         obs selection must be the same as 522 loop and COVOIOP !
            IF((IVNM.EQ.1).OR.(IVNM.EQ.3).OR.(IVNM.EQ.4)) THEN
              IRA=IRA+1
!           Use a pseudo-distance to mix z, U and V obs
!           Default distance= dist on the sphere
              ZPSDIS=ZDIS
              ZX=ZDLO*RA
              ZY=ZDLA*RA
              IF(IVNM.EQ.3) ZPSDIS=RADINIT
     &         +SQRT((ZX/2.)*(ZX/2.)+(ABS(ZY)-RADINIT)*(ABS(ZY)-
     &  RADINIT))
              IF(IVNM.EQ.4) ZPSDIS=RADINIT
     &         +SQRT((ZY/2.)*(ZY/2.)+(ABS(ZX)-RADINIT)*(ABS(ZX)-
     &  RADINIT))
!cc          write(nulout,*) 'select:vnm=',ivnm,' zx=',zx,' zy=',zy,
!cc     1      ' dis=',zdis/radinit,' psdis=',zpsdis/radinit
              IF(ZPSDIS.LT.ZDISMAX)THEN
!cc          write(nulout,*) 'Potential obs'
!cc          write(nulout,*) 'vnm=',ivnm,' zx=',zx,' zy=',zy,
!cc     1      ' dis=',zdis/radinit,' psdis=',zpsdis/radinit

!*    3. If interesting, sort acc.to increasing dist. in each quadrant
!        -------------------------------------------------------------

!             Find quadrant number INDQ : 1=NW,2=NE,3=SW,4=SE
                IF(ZDLO.GT.RPI) ZDLO=ZDLO-2.*RPI
                INDQ=1
                IF(ZDLA.LT.0) INDQ=3
                IF(ZDLO.GT.0) INDQ=1+INDQ
!             Find place to insert in INEAR
                IDIS=INT(ZPSDIS)
                INDPUT=99999
                DO JIND=1,MAX(INNEAR,1)
                  IF (INEAR(JIND,INEADIS).GT.IDIS) THEN
                    INDPUT=JIND
                    GOTO 312
                  ENDIF
                ENDDO
312             CONTINUE
                IF(INDPUT.LT.99999) THEN
!             A place has been found; insert the obs there
                  IF(INNEAR.LT.NOBPAC) INNEAR=INNEAR+1
                  IF(INDPUT.LT.MIN(NOBPAC,INNEAR)) THEN
!               Shift further observations
                    DO JIND=MIN(NOBPAC,INNEAR),INDPUT+1,-1
                      INEAR(JIND,INEALOC)=INEAR(JIND-1,INEALOC)
                      INEAR(JIND,INEAWAG)=INEAR(JIND-1,INEAWAG)
                      INEAR(JIND,INEADIS)=INEAR(JIND-1,INEADIS)
                      INEAR(JIND,INEAQUA)=INEAR(JIND-1,INEAQUA)
                      INEAR(JIND,INEARA)=INEAR(JIND-1,INEARA)
                    ENDDO
                  ENDIF
!             Put the new obs
                  INEAR(INDPUT,INEALOC)=IADLOC
                  INEAR(INDPUT,INEAWAG)=IADWAG
                  INEAR(INDPUT,INEADIS)=IDIS
                  INEAR(INDPUT,INEAQUA)=INDQ
                  INEAR(INDPUT,INEARA)=IRA
                ENDIF
!           Below=end of if ZPSDIS...
              ENDIF
!         Below=end of if IVNM...
            ENDIF
          ENDDO
        ENDDO
!       Now all potentially useful obs are known through INEAR
      ELSE
!       If there is no obs available
        INNEAR=0
      ENDIF

!*    4. Mark the useful obs in ROBSAR, max IOBQUAD per quadrant
!        -------------------------------------------------------

      KNOBS=0
      IF(INNEAR.GT.0) THEN
        DO JQUAD=1,4
          ITOT=1
          DO JOBS=1,INNEAR
            IF((ITOT.LE.IOBQUAD).AND.(INEAR(JOBS,INEAQUA).EQ.JQUAD))THEN
!           Select this one and mark it as such
              ITOT=ITOT+1
              ROBSAR(INEAR(JOBS,INEAWAG)+NCMFLG)=REAINT(0)
              KNOBS=KNOBS+1
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!*    5. List information on the selected obs
!        ------------------------------------

      IF(LOIOB) THEN
!          list observations before quadrant limitation
        WRITE(NULOUT,*)'List of nearest obs :'
        WRITE(NULOUT,*)'(Same order as in INEAR, number=',INNEAR,')'
        WRITE(NULOUT,*)
     &'    LON      LAT      LOCO    WAG     TYP     DIST(km) QUAD RA'
        DO JOBS=1,INNEAR
          IADLOC=INEAR(JOBS,INEALOC)
          IADWAG=INEAR(JOBS,INEAWAG)
          ZLOOB=ROBSAR(IADLOC+NCMLON)*RDEGREES
          ZLAOB=ROBSAR(IADLOC+NCMLAT)*RDEGREES
          ITYP=INTREA(ROBSAR(IADWAG+NCMVNM))
          IDIS=INEAR(JOBS,INEADIS)/1000
          IQUA=INEAR(JOBS,INEAQUA)
          IRA=INEAR(JOBS,INEARA)
          WRITE(NULOUT,512) ZLOOB,ZLAOB,
     &     IADLOC,IADWAG,ITYP,IDIS,IQUA,IRA
512       FORMAT(2F10.1,6I8)
        ENDDO
        WRITE(NULOUT,*) ' '
      ENDIF

      IF(LOIOB) THEN
!        list observations actually selected in ROBSAR
        WRITE(NULOUT,*) 'List of actually selected obs in ROBSAR :'
        WRITE(NULOUT,*)
     &  '     LON      LAT      LOC     WAG     TYP  VAL  OBRA'
      ENDIF
      IU=0
      IV=0
      IZ=0
      IF (MNBOTP(NTEMP).GT.0) THEN
        ICOUNT=0
        IRA=0
        DO JLOC=1,MNBOTP(NTEMP)
          IADLOC=MOBPNT(MPROTP(NTEMP)+JLOC)
          DO JWAG=1,INTREA(ROBSAR(IADLOC+NCMNLV))
            ICMHLN = INTREA(ROBSAR(IADLOC+NCMHLN))
            ICMBLN = INTREA(ROBSAR(IADLOC+NCMBLN))
            IADWAG=IADLOC+ICMHLN+(JWAG-1)*ICMBLN
            IVNM=INTREA(ROBSAR(IADWAG+NCMVNM))
!         obs selection must be the same as 392 loop and COVOIOP !
            IF((IVNM.EQ.1).OR.(IVNM.EQ.3).OR.(IVNM.EQ.4)) THEN
              IRA=IRA+1
              IF(INTREA(ROBSAR(IADWAG+NCMFLG)).EQ.0) THEN
                ICOUNT=ICOUNT+1
                IF(ICOUNT.GT.NOBPAC)
     &           CALL ABOR1('Error COVOIOB in obs count')
                ZLOOB=ROBSAR(IADLOC+NCMLON)
                ZLAOB=ROBSAR(IADLOC+NCMLAT)
                ITYP=INTREA(ROBSAR(IADWAG+NCMVNM))
                IF(ITYP.EQ.1) IZ=IZ+1
                IF(ITYP.EQ.3) IU=IU+1
                IF(ITYP.EQ.4) IV=IV+1
                ZVAL=ROBSAR(IADWAG+NCMVAR)
                IFLAG=INTREA(ROBSAR(IADWAG+NCMFLG))
                POBLON(ICOUNT)=ZLOOB
                POBLAT(ICOUNT)=ZLAOB
                KOBVNM(ICOUNT)=ITYP
                KOBRA(ICOUNT)=IRA
                IF(LOIOB) WRITE(NULOUT,523) ZLOOB*RDEGREES,ZLAOB*
     &           RDEGREES,
     &           IADLOC,IADWAG,ITYP,ZVAL,IRA
523             FORMAT(2F10.1,3I8,F10.1,2I8)
              ENDIF
            ENDIF
          ENDDO
        ENDDO
        IF(LVERBAN) WRITE(NULOUT,*) ICOUNT,' obs are selected:     ',
     &    '           ',IZ,' z, ',IU,' U, ',IV,' V.'
        IF(LOIOB) THEN
          WRITE(NULOUT,*) ' '
          WRITE(NULOUT,*) ' End of COVOIOB selection for this point.'
        ENDIF
      ENDIF

      RETURN
      END SUBROUTINE COVOIOB
