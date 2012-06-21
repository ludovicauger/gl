      SUBROUTINE SUPRFFCE

!**** *SUPRFFCE*  - CALCULATE GLOBAL MEAN PROFILE OF BACKGROUND ERROR

!     PURPOSE.
!     --------

!        CALCULATE THE GLOBAL MEAN PROFILE OF BACKGROUND ERROR

!**   INTERFACE.
!     ----------

!        *CALL* *SUPRFFCE

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------

!     AUTHOR.
!     -------

!        M. Fisher    *ECMWF*

!     MODIFICATIONS.
!     --------------

!     ------------------------------------------------------------------


      USE YOMCT0   , ONLY : NPROC    ,LMESSP
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NGPTOT   ,NGPTOTG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMJG    , ONLY : LIOFCE   ,FCEIMN   ,NIOFCE   ,NOFCEF   ,
     &            NPCKFFCE ,NEXPBFCE
      USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NCIST    ,NCIEND   ,
     &            NSLBR
      USE YOMFCEB  , ONLY : NLENFCEB ,FCEBUF   ,NSTAFCEB
      USE YOMGC    , ONLY : GAW

      IMPLICIT LOGICAL (L)


      REAL  ZFCE(NPROMA,NOFCEF)
      REAL, ALLOCATABLE :: ZGLOBAL(:),ZLOCAL(:,:)

      INTERFACE
#include "sc2rdg.h"
#include "gatherbdy.h"
      END INTERFACE

!     ------------------------------------------------------------------

!       1. CALCULATE HORIZONTAL INTEGRAL OF BACKGROUND ERRORS

      ZSUMA=0.
      IN=0
      IF(LIOFCE) THEN
        IMAXRECS=NDGEN-NDGSA+1
        IREADS=0
        IDUM=1
        CALL MIOBUFR(NIOFCE,IDUM,ZDUM,ZDUM,IDUM)
        CALL MIOSREC(NIOFCE,IREADS,0,IMAXRECS,0,0)
      ENDIF

      IF (LMESSP) THEN
        ALLOCATE (ZLOCAL(NGPTOT,NOFCEF))
        ZLOCAL(:,:) = 0.
        FCEIMN(:)=0.
        IPCT=1

        MESSP_LOOP : DO JKGLO=1,NGPTOT,NPROMA
          ISTC=1
          IENDC=MIN(NPROMA,NGPTOT-JKGLO+1)
          CALL SC2RDG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,FCEBUF,
     &         NLENFCEB,NSTAFCEB(IPCT),JKGLO,LIOFCE,
     &         ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

          DO JK=ISTC,IENDC
            ZDA    = GAW(JKGLO-1+JK)
            ZSUMA  = ZSUMA + ZDA
            ZLOCAL(JKGLO-1+JK,:) = ZLOCAL(JKGLO-1+JK,:)
     &                          +ZDA*ZFCE(JK,:)*ZFCE(JK,:)
          ENDDO
        ENDDO  MESSP_LOOP

!--- GATHER THE GLOBAL SUM OF AREA OVER ALL GRIDBOXES (SAFETY CHECK)

        IF (NPROC.GT.1) THEN
          CALL GATHERSUM(ZSUMA,ZSUMAG,1)
          ZSUMA = ZSUMAG
        ENDIF

        IF (ABS(ZSUMA-1.0).GT.1e-5) THEN
          WRITE (NULOUT,*) 'ERROR IN SUPRFFCE: GLOBAL SUM OF GAW<>1'
          CALL ABOR1 ('ERROR IN SUPRFFCE: GLOBAL SUM OF GAW<>1')
        ENDIF

!--- GATHER THE GLOBAL ARRAY FOR EACH VARIABLE AND CALCULATE THE MEAN

        IF (NPROC.GT.1) THEN
          ALLOCATE(ZGLOBAL(NGPTOTG))
! Next statement because of compiler bug (frt9703)
!OCL SCALAR
          DO JVAR=1,NOFCEF
            CALL GATHERBDY(ZLOCAL(:,JVAR),ZGLOBAL)
            DO JGP=1,NGPTOTG
              FCEIMN(JVAR) = FCEIMN(JVAR) + ZGLOBAL(JGP)
            ENDDO
          ENDDO

          DEALLOCATE(ZGLOBAL)
        ELSE
          DO JVAR=1,NOFCEF
            DO JGP=1,NGPTOTG
              FCEIMN(JVAR) = FCEIMN(JVAR) + ZLOCAL(JGP,JVAR)
            ENDDO
          ENDDO
        ENDIF

        DEALLOCATE (ZLOCAL)

!--- CONVERT VARIANCE TO STANDARD DEVIATION

        FCEIMN(:) = SQRT(FCEIMN(:))

      ELSE

        FCEIMN(:)=0.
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
     &           NLENFCEB,NSTAFCEB(IPCT),1,LIOFCE,
     &           ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)
            DO JLAT=ISTROW,IENDROW
              ILON = NLOEN(JLAT)
              IROF = NSTABUF(JLAT)
              DO JLON=1,ILON
                IROF  = IROF+1
                ZDA   = GAW(JLON+NSTAGP(JLAT))
                ZSUMA = ZSUMA + ZDA
                FCEIMN(:) = FCEIMN(:) + ZDA*ZFCE(IROF,:)*ZFCE(IROF,:)
              ENDDO
            ENDDO
          ENDIF
        ENDDO  SHMEM_LOOP

        FCEIMN(:) = SQRT(FCEIMN(:))
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUPRFFCE
