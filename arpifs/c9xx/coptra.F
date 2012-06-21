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
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULERR
      USE YOMCT0   , ONLY : LIOGPP   ,LIOGP5   ,LRPOLE   ,LMESSP
      USE YOMCT3   , ONLY : NSTEP    ,NSPLI
      USE YOMDIM   , ONLY : NDGL     ,NDGSA    ,NDGEN    ,NPROMA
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
      REAL ZSPECBUF(SIZE(SPA3)+SIZE(SPA2))

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
#include "fillb.h"
#include "emptb.h"
      END INTERFACE

!     ------------------------------------------------------------------

!*       1.    WRITE TRAJECTORY IN CORE.
!              -------------------------

      IF(.NOT.LTRREF)THEN
        IF (.NOT.ALLOCATED(SPECTRAJ)) THEN
          CALL ABOR1('COPTRA:SPECTRAJ NOT ALLOCATED')
        ENDIF
        IF(CDCONF.EQ.'T')THEN
!MH            WRITE(UNIT=NULOUT,FMT='('' WRITE THE TRAJECTORY IN CORE''
!MH     S      ,'' NSTEP= '',I5,'' NSPLI = '',I5,2X,2I5)')
!MH     S          NSTEP,NSPLI,NSTART,NSTOP

!*       1.1   COPY SPECTRAL FIELDS

          IS3 = SIZE(SPA3)
          IS2 = SIZE(SPA2)
          IS  = IS2+IS3
#ifdef CRAY
          DO J=1,IS3
            ZSPECBUF(J)=SPA3(J,1,1)
          ENDDO
          DO J=1,IS2
            ZSPECBUF(IS3+J)=SPA2(J,1)
          ENDDO
#else
          ZSPECBUF(1:IS3) = RESHAPE(SPA3,SHAPE(ZSPECBUF(1:IS3)))
          ZSPECBUF(IS3+1:IS) =
     &     RESHAPE(SPA2,SHAPE(ZSPECBUF(IS3+1:IS)))
#endif
          ISTA = 1
          CALL FILLB(IS,ZSPECBUF,SPECTRAJ(:,NSTEP,NSPLI),
     &     IS,ISTA,NPCKFTR,NEXPBTR)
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
     &           GPPBUF,NLENGPPB,NSTAGPPB(IPCT)+(JSTGLO-1)*NGP,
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
     &           GP5BUF,NLENGP5B,NSTAGP5B(IPCT)+(JSTGLO-1)*NGP5,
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
     &             GPPBUF,NLENGPPB,NSTAGPPB(IPCT),LIOGPP,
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
     &             GP5BUF,NLENGP5B,NSTAGP5B(IPCT),LIOGP5,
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
          IS3 = SIZE(SP5A3)
          IS2 = SIZE(SP5A2)
          IS  = IS2+IS3
          ISTA = 1
          CALL EMPTB(IS,ZSPECBUF,SPECTRAJ(:,NSTEP,NSPLI),
     &     IS,ISTA,NPCKFTR,NEXPBTR)
#ifdef CRAY
          DO J=1,IS3
            SP5A3(J,1,1)=ZSPECBUF(J)
          ENDDO
          DO J=1,IS2
            SP5A2(J,1)=ZSPECBUF(IS3+J)
          ENDDO
#else
          SP5A3(:,:,:) = RESHAPE(ZSPECBUF(1:IS3),SHAPE(SP5A3))
          SP5A2(:,:) = RESHAPE(ZSPECBUF(IS3+1:IS),SHAPE(SP5A2))
#endif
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

      RETURN
      END SUBROUTINE COPTRA







