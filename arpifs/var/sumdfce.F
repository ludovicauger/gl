      SUBROUTINE SUMDFCE

!**** *SUMDFCE*  - CALCULATE HORIZONTAL PATTERN OF BACKGROUND ERROR

!     PURPOSE.
!     --------

!        CALCULATE THE HORIZONTAL PATTERN OF BACKGROUND ERROR, FGMWNE.
!        THE STANDARD DEVIATION OF BACKGROUND ERROR IS: FGMWNE*FCEMN

!**   INTERFACE.
!     ----------

!        *CALL* *SUMDFCE()*

!     METHOD.
!     -------

!     The pressure weighted vertical integral of the background errors is
!     calculated and then normalized so that its area weighted average is
!     one.

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        Bill Heckley  15:10:91 - Use of MIOLIB for IO on fc error files
!        and Mats Hamrud
!        Bill Heckley  20:11:91 - largely re-written for efficiency
!        Bill Heckley  04:02:92 - Change record order on MIOfile and add
!                             provision for both height and temperature
!                             (both filled with height for the moment).
!        Bill Heckley  19:05:93 - Consistency between P and u,v cov.
!        Erik Andersson 15:06:94- Use the pattern of the level 18 height
!              sigma-b, normalize it, assign the magnitude at each
!              level as given from the covariance statistics, 
!        Mike Fisher 26:10:95 Use mass-weighted vertically averaged
!              variances instead of level 18 to specify the horizontal
!              pattern of sigma-b.
!        Lars Isaksen  05:05:96 - Adapted for Message Passing
!        Mike Fisher 01-08-96 - Weight vertical integral using FCEMN
!                               rather than pressure
!        Mike Fisher 19-12-96 - ZFACHR restricted to tropics
!        Mike Fisher 19-12-96 - Use GAW for grid box area
!        Mike Fisher 19-12-96 - Set FGMWNE constant if LCFCE==.t.
!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NDGENL   ,
     &            NFLEVG   ,NPROMA
      USE YOMCST   , ONLY : RPI
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NGPTOTG
      USE YOMLEG   , ONLY : RLATI
      USE YOMLUN   , ONLY : NULOUT
      USE YOMJG    , ONLY : LIOFCE   ,LUVPAT   ,LCFCE    ,LFACHR   ,
     &            NFCEMVO  ,NFCEMZ   ,FCEMN    ,FGMWNE   ,NIOFCE   ,
     &            NOFCEF   ,NPCKFFCE ,NEXPBFCE
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBZ   ,FCEBUF   ,
     &            NSTAFCEB
      USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,NPTRFLOFF
      USE YOMGC    , ONLY : GAW

      IMPLICIT LOGICAL (L)


      REAL , DIMENSION(10)  :: ZXT=(/
     &     0.667,0.714,0.833,1.00,1.00,1.00,1.00,1.00,1.00,1.00/)
      REAL,TARGET  :: ZFCE   (NPROMA,NOFCEF)
      REAL,POINTER :: ZFCEVO (:,:)
      REAL,POINTER :: ZFCEHGT(:,:)

      REAL, ALLOCATABLE :: ZFGMWNE(:)


      INTERFACE
#include "sc2rdg.h"
#include "gatherbdy.h"
      END INTERFACE


!     ------------------------------------------------------------------

!*    0.2   Vertically integrate height or vorticity, and normalize it.
!           -----------------------------------------------------------

      IF (LUVPAT) THEN
        ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
      ELSE
        ZFCEHGT => ZFCE(:,NFCEBZ +1:NFCEBZ +NFLEVG)
      ENDIF

      IVAR=3
      ZSUMP=0.
      ZSUMA=0.
      IN=0
      IF(LIOFCE) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOFCE,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOFCE,IREADS,0,IMAXRECS,0,0)
      ENDIF

!--- MESSAGE PASSING

      IF (LMESSP) THEN
        IF (LCFCE) THEN
          DO JKT=1,NGPTOT
            FGMWNE(JKT)=1.0
          ENDDO
        ELSE

!--- LOOP OVER LATITUDES

          IPCT=1

          MESSP_LOOP : DO JKGLO=1,NGPTOT,NPROMA
            ISTC=1
            IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
            CALL SC2RDG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &           NLENFCEB,NSTAFCEB(IPCT)+(JKGLO-1)*NOFCEF,LIOFCE,
     &           ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

!--- LOOP OVER NPROMA PACKAGE (Message Passing version)

            DO JK=ISTC,IENDC

!--- WEIGHTED SUM OVER LEVELS (Message Passing version)

              FGMWNE(JKGLO-1+JK) = 0.

              DO JLEV=1,NFLEVG
                IF (LUVPAT) THEN
                  ZVAR = (ZFCEVO(JK,JLEV)/FCEMN(JLEV,NFCEMVO))**2
                ELSE
                  ZVAR = (ZFCEHGT(JK,JLEV)/FCEMN(JLEV,NFCEMZ))**2
                ENDIF
                FGMWNE(JKGLO-1+JK) = FGMWNE(JKGLO-1+JK) + ZVAR
              ENDDO

!--- WEIGHT WITH GRIDBOX AREA

              ZDA   = GAW(JKGLO-1+JK)
              FGMWNE(JKGLO-1+JK) = FGMWNE(JKGLO-1+JK)*ZDA
              ZSUMA = ZSUMA + ZDA
            ENDDO
          ENDDO  MESSP_LOOP

!--- GATHER THE GLOBAL SUM OF AREA OVER ALL GRIDBOXES (SAFETY CHECK)

          IF (NPROC.GT.1) THEN
            CALL GATHERSUM(ZSUMA,ZSUMAG,1)
            ZSUMA   = ZSUMAG
          ENDIF

          IF (ABS(ZSUMA-1.0).GT.1e-5) THEN
            WRITE (NULOUT,*) 'ERROR IN SUMDFCE: GLOBAL SUM OF GAW<>1'
            CALL ABOR1 ('ERROR IN SUMDFCE: GLOBAL SUM OF GAW<>1')
          ENDIF

! NORMALIZE SO THAT FGMWNE BECOMES A HORIZONTAL INDEX OF FC ERROR
! THIS IS ONLY DONE FOR THIS PE'S GRID POINTS BASED ON THE GLOBAL ZSUM.

          IF (NPROC.GT.1) THEN
            ALLOCATE(ZFGMWNE(NGPTOTG))
            CALL GATHERBDY(FGMWNE,ZFGMWNE)
            ZSUMP = SUM (ZFGMWNE(1:NGPTOTG))
            DEALLOCATE(ZFGMWNE)
          ELSE
            ZSUMP = SUM (FGMWNE(1:NGPTOTG))
          ENDIF


          FGMWNE(:)=SQRT(FGMWNE(:)/GAW(:)/ZSUMP)

! INCREASE BACKGROUND ERRORS IN TROPICAL AREAS ACCORDING TO HR
! (TONY HOLLINGSWORTH)
! THIS IS MOST PROBABLY CORRECT AT JET LEVEL, BUT NOT IN LOWER
! TROPOSPHERE AND IN THE STRATOSPHERE. EXPERIENCE SHOWED THAT THE
! TROPICAL SIGMA-B WITHOUT ZFACHR WERE TOO SMALL /ERIK ANDERSSON
! IN THE MESSAGE PASSING VERSION A LATITUDE LOOP IN NEEDED TOO

          IF (LFACHR) THEN
            DO JLATLOC=1,NDGENL
              IROF=NSTAGP(JLATLOC)-1
              ZLAT=ABS(RLATI(JLATLOC))
              Z10DEG=RPI/18.
              ILAT=INT(ZLAT/Z10DEG)
              IX=ILAT+1
              ZDX=ZLAT/Z10DEG-ILAT
              ZFACHR=ZXT(6)/( ZXT(IX)+ZDX*(ZXT(IX+1)-ZXT(IX)) )
              DO JLON = NSTA(NPTRFLOFF+JLATLOC,MYSETB),
     &                  NSTA(NPTRFLOFF+JLATLOC,MYSETB)+
     &                  NONL(NPTRFLOFF+JLATLOC,MYSETB)-1
                IROF=IROF+1
                FGMWNE(IROF)=FGMWNE(IROF)*ZFACHR
              ENDDO
            ENDDO
          ENDIF
        ENDIF

      ELSE

        IF (LCFCE) THEN
          DO JLAT=1,NDGL
            ILON = NLOEN(JLAT)
            DO JLON=1,ILON
              FGMWNE(JLON+NSTAGP(JLAT)) = 1.0
            ENDDO
          ENDDO
        ELSE
          SHMEM_LOOP : DO JJPCT=NDGSA,NSLBR
            IF (NSLBCT(3,JJPCT) .EQ. 1 ) THEN
              ISTROW  = MAX(1,NSLBCT(1,JJPCT))
              IENDROW = MIN(NDGL,NSLBCT(2,JJPCT))
              IST    = NCIST(ISTROW)
              IEND   = NCIEND(IENDROW)
              IPCT   = JJPCT
              ISTC   = NCIST(ISTROW)
              IENDC  = NCIEND(IENDROW)
              CALL SC2RDG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &             NLENFCEB,NSTAFCEB(IPCT),LIOFCE,
     &             ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)
              DO JLAT=ISTROW,IENDROW
                ILON = NLOEN(JLAT)
                IN=IN+ILON

!--- LOOP OVER LONGITUDES  (Shared Memory version)

                IROF = NSTABUF(JLAT)
                DO JLON=1,ILON
                  IROF = IROF+1

!--- WEIGHTED SUM OVER LEVELS  (Shared Memory version)

                  FGMWNE(JLON+NSTAGP(JLAT)) = 0.

                  DO JLEV=1,NFLEVG
                    IF (LUVPAT) THEN
                      ZVAR = (ZFCEVO(IROF,JLEV)/FCEMN(JLEV,NFCEMVO))**2
                    ELSE
                      ZVAR = (ZFCEHGT(IROF,JLEV)/FCEMN(JLEV,NFCEMZ))**2
                    ENDIF

                    FGMWNE(JLON+NSTAGP(JLAT)) =
     &               FGMWNE(JLON+NSTAGP(JLAT)) + ZVAR
                  ENDDO

                  ZDA    = GAW(JLON+NSTAGP(JLAT))
                  ZSUMP  = ZSUMP + ZDA*FGMWNE(JLON+NSTAGP(JLAT))
                  ZSUMA  = ZSUMA + ZDA
                ENDDO
              ENDDO
            ENDIF
          ENDDO  SHMEM_LOOP

! NORMALIZE SO THAT FGMWNE BECOMES A HORIZONTAL INDEX OF FC ERROR (SM)

          DO JLAT=1,NDGL
            ILON = NLOEN(JLAT)
            DO JLON=1,ILON
              FGMWNE(JLON+NSTAGP(JLAT))=
     &         SQRT(FGMWNE(JLON+NSTAGP(JLAT))*ZSUMA/ZSUMP)
            ENDDO
          ENDDO

! INCREASE BACKGROUND ERRORS IN TROPICAL AREAS ACCORDING TO HR
! (TONY HOLLINGSWORTH)
! THIS IS MOST PROBABLY CORRECT AT JET LEVEL, BUT NOT IN LOWER
! TROPOSPHERE AND IN THE STRATOSPHERE. EXPERIENCE SHOWED THAT THE
! TROPICAL SIGMA-B WITHOUT ZFACHR WERE TOO SMALL /ERIK ANDERSSON
!       SHARED MEMORY VERSION

          IF (LFACHR) THEN
            DO JLAT=1,NDGL
              ZLAT=ABS(RLATI(JLAT))
              Z10DEG=RPI/18.
              ILAT=INT(ZLAT/Z10DEG)
              IX=ILAT+1
              ZDX=ZLAT/Z10DEG-ILAT
              ZFACHR=ZXT(6)/( ZXT(IX)+ZDX*(ZXT(IX+1)-ZXT(IX)) )
              ILON = NLOEN(JLAT)
              DO JLON=1,ILON
                FGMWNE(JLON+NSTAGP(JLAT))=
     &                FGMWNE(JLON+NSTAGP(JLAT))*ZFACHR
              ENDDO
            ENDDO
          ENDIF
        ENDIF

        DO JLAT=1,NDGL
          IOFF=NSTAGP(JLAT)
          FGMWNE(0            +IOFF) = FGMWNE(NLOEN(JLAT)+IOFF)
          FGMWNE(NLOEN(JLAT)+1+IOFF) = FGMWNE(1          +IOFF)
          FGMWNE(NLOEN(JLAT)+2+IOFF) = FGMWNE(2          +IOFF)
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUMDFCE
