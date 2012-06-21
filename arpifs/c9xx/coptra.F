      SUBROUTINE COPTRA(CDCONF)

!**** *COPTRA*  - copies the trajectory of the model

!     Purpose.
!     --------
!     Copy the trajectory

!**   Interface.
!     ----------
!        *CALL* *COPTRA(CDCONF)

!        Explicit arguments :     CDCONF - configuration of call
!        --------------------


!        Implicit arguments :      The state varaibles of the model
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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-03-02
!        Modified : 93-04-13 L. Labbe (computes trajectory orography)
!        Modified 95-06-06 by L.Isaksen : Reordering of spectral arrays
!        Modified 96-02-02 by L.Isaksen : Message Passing option added
!        Modified 97-10-28 by E.Andersson : Loops faster than F90-RESHAPE
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULERR
      USE YOMCT0   , ONLY : LIOGPP   ,LIOGP5   ,LRPOLE   ,LMESSP
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA   ,
     &            NFLEVL   ,NS3D     ,NS2D     ,NSPEC2
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SP5A3    ,SP5A2    ,
     &            SP7A3    ,SP7A2    ,SP5OR
      USE YOMDPHY  , ONLY : NGP      ,NGPP     ,NVPD     ,NGP5     ,
     &            NPH0     ,NPH5
      USE YOMSPT   , ONLY : SPECTRAJ
      USE YOMGEM   , ONLY : NGPTOT
      USE YOMSPT7  , ONLY : SPA3T7   ,SPA2T7
      USE YOMVAR   , ONLY : LTRREF
      USE YOMSENS  , ONLY : LOROCTV
      USE YOMSC2   , ONLY : NSLBCT   ,NCIST    ,NCIEND   ,NSLBR
      USE YOMIOS   , ONLY : NIOGPP   ,NBLIOGP  ,NIOBFGP  ,NPCKFGP  ,
     &            NEXPBGP  ,NIOGP5   ,NPCKFGP5 ,NEXPBGP5
      USE YOMGPPB  , ONLY : NLENGPPB ,GPPBUF   ,NSTAGPPB
      USE YOMGP5B  , ONLY : NLENGP5B ,GP5BUF   ,NSTAGP5B
      USE PTRGP0   , ONLY : MGP0
      USE PTRGP5   , ONLY : MGP5
      USE PTRGPD   , ONLY : MGPD
      USE PTRGPD5  , ONLY : MGPD5
      USE YOMVWRK  , ONLY : NPCKFTR  ,NEXPBTR

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDCONF
      REAL ZGP(NPROMA,NGP)
      REAL ZGP5(NPROMA,NGP5)
      REAL,ALLOCATABLE :: ZSPECBUF(:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "fillb.h"
#include "emptb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE TRAJECTORY IN CORE.
!              -------------------------

      ALLOCATE (ZSPECBUF(SIZE(SPA3)+SIZE(SPA2)))
      IF(.NOT.LTRREF)THEN
        IF (.NOT.ALLOCATED(SPECTRAJ)) THEN
          CALL ABOR1('COPTRA:SPECTRAJ NOT ALLOCATED')
        ENDIF
        IF(CDCONF.EQ.'T')THEN
!MH            WRITE(UNIT=NULOUT,FMT='('' WRITE THE TRAJECTORY IN CORE''
!MH     S      ,'' NSTEP= '',I5,'' NSPLI = '',I5,2X,2I5)')
!MH     S          NSTEP,NSPLI,NSTART,NSTOP

!*       1.1   COPY SPECTRAL FIELDS

          IX=0
          DO JF=1,NS3D
            DO JLEV=1,NFLEVL
              DO JS=1,NSPEC2
                IX=IX+1
                ZSPECBUF(IX) = SPA3(JLEV,JS,JF)
              ENDDO
            ENDDO
          ENDDO

          DO JF=1,NS2D
            DO JS=1,NSPEC2
              IX=IX+1
              ZSPECBUF(IX) = SPA2(JS,JF)
            ENDDO
          ENDDO

          ISTA = 1
          CALL FILLB(IX,ZSPECBUF,SPECTRAJ(:,NSTEP,NSPLI),
     &     IX,ISTA,NPCKFTR,NEXPBTR)
          IZBF = SIZE(SPECTRAJ(:,NSTEP,NSPLI))
          IF(ISTA-1.GT.IZBF) THEN
            WRITE(NULERR,*)'COPTRA:SPECTRAJ TOO SMALL',ISTA-1,IZBF
            CALL ABOR1('COPTRA:SPECTRAJ TOO SMALL')
          ENDIF

!*       1.2   COPY SURFACE FIELDS
!*   WORKS ONLY AS LONG AS THE SURFACE FIELDS ARE KEPT CONSTANT

          IF(NPH0.NE.0 .AND. NPH5.NE.0) THEN
            LLPOLE=LRPOLE.AND.NDGSA.LT.0
            IF(LIOGPP) THEN
              IMAXRECS=NDGEN-NDGSA+1
              IREADS=0
              CALL MIOBUFR(NIOGPP,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
              CALL MIOSREC(NIOGPP,IREADS,0,IMAXRECS,0,0)
            ENDIF
            IF(LIOGP5) THEN
              IMAXRECS=NDGEN-NDGSA+1
              IREADS=0
              CALL MIOBUFR(NIOGP5,NIOBFGP,ZDUM,ZDUM,NBLIOGP)
              CALL MIOSREC(NIOGP5,IREADS,0,IMAXRECS,0,0)
            ENDIF
            IF (LMESSP) THEN
              IPCT=1
              DO JSTGLO=1,NGPTOT,NPROMA
                IST =1
                IEND=MIN(NPROMA,NGPTOT-JSTGLO+1)

                CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &           GPPBUF,NLENGPPB,NSTAGPPB(IPCT),JSTGLO,
     &           LIOGPP,IST,IEND,NPCKFGP,NEXPBGP,ZGP)

                DO JF=1,NGPP
                  DO JROF=IST,IEND
                    ZGP5(JROF,JF+MGP5-1)=ZGP(JROF,JF+MGP0-1)
                  ENDDO
                ENDDO
                DO JF=1,NVPD
                  DO JROF=IST,IEND
                    ZGP5(JROF,JF+MGPD5-1)=ZGP(JROF,JF+MGPD-1)
                  ENDDO
                ENDDO
                CALL SC2WRG(NPROMA,IPCT,NGP5,NIOGP5,NDGSA,
     &           GP5BUF,NLENGP5B,NSTAGP5B(IPCT),JSTGLO,
     &           LIOGP5,IST,IEND,NPCKFGP5,NEXPBGP5,ZGP5)
              ENDDO
            ELSE
              DO JJPCT=NDGSA,NSLBR
                IF(NSLBCT(3,JJPCT).EQ.1) THEN
                  IPCT=JJPCT
                  IGL1=NSLBCT(1,IPCT)
                  IGL2=NSLBCT(2,IPCT)
                  IF(LLPOLE) THEN
                    IGLST=MAX(0,IGL1)
                    IGLEN=MIN(NDGL+1,IGL2)
                  ELSE
                    IGLST=MAX(1,IGL1)
                    IGLEN=MIN(NDGL,IGL2)
                  ENDIF
                  IST  = NCIST(IGLST)
                  IEND = NCIEND(IGLEN)

                  CALL SC2RDG(NPROMA,IPCT,NGP,NIOGPP,NDGSA,
     &             GPPBUF,NLENGPPB,NSTAGPPB(IPCT),1,LIOGPP,
     &             IST,IEND,NPCKFGP,NEXPBGP,ZGP)

                  DO JF=1,NGPP
                    DO JROF=IST,IEND
                      ZGP5(JROF,JF+MGP5-1)=ZGP(JROF,JF+MGP0-1)
                    ENDDO
                  ENDDO
                  DO JF=1,NVPD
                    DO JROF=IST,IEND
                      ZGP5(JROF,JF+MGPD5-1)=ZGP(JROF,JF+MGPD-1)
                    ENDDO
                  ENDDO
                  CALL SC2WRG(NPROMA,IPCT,NGP5,NIOGP5,NDGSA,
     &             GP5BUF,NLENGP5B,NSTAGP5B(IPCT),1,LIOGP5,
     &             IST,IEND,NPCKFGP5,NEXPBGP5,ZGP5)
                ENDIF
              ENDDO
            ENDIF
          ENDIF

!     ------------------------------------------------------------------

!*       2.    READ TRAJECTORY IN CORE.
!              ------------------------

        ELSEIF(CDCONF.EQ.'B')THEN
!MH            WRITE(UNIT=NULOUT,FMT='('' READ  THE TRAJECTORY IN CORE''
!MH     S       ,'' NSTEP= '',I5,'' NSPLI = '',I5,2X,2I5)')
!MH     S           NSTEP,NSPLI,NSTART,NSTOP
          IX  = NSPEC2*NFLEVL*NS3D+NSPEC2*NS2D
          ISTA = 1
          CALL EMPTB(IX,ZSPECBUF,SPECTRAJ(:,NSTEP,NSPLI),
     &     IX,ISTA,NPCKFTR,NEXPBTR)

          IX=0
          DO JF=1,NS3D
            DO JLEV=1,NFLEVL
              DO JS=1,NSPEC2
                IX=IX+1
                SP5A3(JLEV,JS,JF) = ZSPECBUF(IX)
              ENDDO
            ENDDO
          ENDDO

          DO JF=1,NS2D
            DO JS=1,NSPEC2
              IX=IX+1
              SP5A2(JS,JF) = ZSPECBUF(IX)
            ENDDO
          ENDDO
        ENDIF
!     ------------------------------------------------------------------

      ELSE
!*       3.    WRITE Reference IN CORE.
!              ------------------------

        IF(CDCONF.EQ.'T')THEN
!MH           WRITE(UNIT=NULOUT,FMT='('' WRITE THE Reference IN CORE''
!MH     S       ,'' NSTEP= '',I5,2X,2I5)')
!MH     S       NSTEP,NSTART,NSTOP
          SPA3T7(:,:,:,NSTEP) = SPA3(:,:,:)
          SPA2T7(:,:,NSTEP) = SPA2(:,:)

!     ------------------------------------------------------------------

!*       4.    Read Reference IN CORE.
!              -----------------------

        ELSEIF(CDCONF.EQ.'B')THEN
!MH            WRITE(UNIT=NULOUT,FMT='('' READ  THE Reference IN CORE''
!MH     S      ,'' NSTEP= '',I5,2X,2I5)')
!MH     S        NSTEP,NSTART,NSTOP
          SP7A3(:,:,:) = SPA3T7(:,:,:,NSTEP)
          SP7A2(:,:) = SPA2T7(:,:,NSTEP)
        ENDIF
      ENDIF

!     ------------------------------------------------------------------

!*       5.    Read Reference IN CORE.
!              -----------------------

      IF(LTRREF)THEN
!       ...
      ELSE
        IF(LOROCTV)THEN
          CALL SUOROG(SP5OR,.TRUE.)
        ENDIF
      ENDIF
      DEALLOCATE (ZSPECBUF)

      RETURN
      END SUBROUTINE COPTRA







