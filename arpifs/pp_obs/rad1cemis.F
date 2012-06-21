      SUBROUTINE RAD1CEMIS( KCURPO,ISSIOB,PANGL,ZANGL,
     &            ZUF5,ZVF5,ZLS5,ZTS5,ZSN5,ZWS5)
 

! ROUTINE.
! --------
!    RAD1CEMIS

! PURPOSE.
! --------
!     ROUTINE CALLED BY IFS OBSERVATION SCREENING MODULE TO 
!     ESTIMATE SURFACE EMISSIVITY FOR LEVEL-1C RADIANCE OBSERVATIONS AND LOAD
!     INTO "ROBSAR ARRAY" FOR LATER USE BY ANALYSIS

! INPUT.
! ------
!     KCURPO 
!     ISENSOR - input satellite sensor indicator
!     PANGL - input satellite nadir angle (deg)
!     ZANGL - input satellite zenith angle (deg)
!     PU10- input model 10m wind U component
!     PV10- input model 10m wind V component
!     PLS - input model land/sea flag
!     PTS - input model skin temperature
!     PSN - input model snow cover
!     PWS - input model soil moisture

! OUTPUT.
! -------
!    NONE

! EXTERNALS.
! ----------
!    EMIS_IR,EMIS_MW

! AUTHOR.
! -------
! Tony McNally (aug 98) 

      USE YOMOBA   , ONLY : ROBSAR
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMFBL   ,NCMPPP   ,NCMTORB ,
     &            NCMFOE   ,NCMPER   ,NCMRBLN  ,NCMTORB
      USE YOMDIMO  , ONLY : NMXTCH
      USE YOMLUN   , ONLY : NULOUT   ,NULERR
      REAL ZEMIS(NMXTCH)

#include "fcobs.h"

             IF (ISSIOB.EQ.1.OR.
     &           ISSIOB.EQ.3.OR.
     &           ISSIOB.EQ.4) THEN

               CALL EMIS_MW(ISSIOB,
     &                       PANGL,
     &                       ZANGL,
     &                        ZUF5,
     &                        ZVF5,
     &                        ZLS5,
     &                        ZTS5,
     &                        ZSN5,
     &                        ZWS5,
     &                        ZEMIS    )

             ELSE IF (ISSIOB.EQ.0) THEN

               CALL EMIS_IR(ISSIOB,
     &                       PANGL,
     &                       ZANGL,
     &                        ZUF5,
     &                        ZVF5,
     &                        ZLS5,
     &                        ZTS5,
     &                        ZSN5,
     &                        ZWS5,
     &                        ZEMIS    )

             ELSE

               CALL ABOR1('UNRECOGNIZED SENSOR INDICATOR')

             ENDIF

      INLV = INTREA(ROBSAR(KCURPO+NCMNLV))
      IPOS = KCURPO + INTREA(ROBSAR(KCURPO+NCMHLN))
      IBLN = INTREA(ROBSAR(KCURPO+NCMBLN))

      DO JNLV = 1,INLV                  !loop over all body entries (20ir/4mw)
        ILEV = IPOS+(JNLV-1)*IBLN       !start position for body
        IND = AINT(ROBSAR(ILEV+NCMPPP)) !chan # from body

        IF(ISSIOB.EQ.0)THEN !HIRS

          DO INN = 1,20 
            IF(INN.EQ.IND) THEN !chan # eq chan # from body
              ROBSAR(ILEV+NCMPER) = ZEMIS(INN)
            ENDIF
          ENDDO

        ELSE IF(ISSIOB.EQ.1)THEN !MSU

          DO INN = 1,4  
            IF(INN.EQ.IND) THEN !chan # eq chan # from body
              ROBSAR(ILEV+NCMPER) = ZEMIS(INN+20)
            ENDIF
          ENDDO

        ELSE IF(ISSIOB.EQ.3)THEN !AMSU-A

          DO INN = 1,15
            IF(INN.EQ.IND) THEN !chan # eq chan # from body
              ROBSAR(ILEV+NCMPER) = ZEMIS(INN+27)
            ENDIF
          ENDDO

        ELSE IF(ISSIOB.EQ.4)THEN !AMSU-B

          DO INN = 1,5
            IF(INN.EQ.IND) THEN !chan # eq chan # from body
              ROBSAR(ILEV+NCMPER) = ZEMIS(INN+42)
            ENDIF
          ENDDO


        ENDIF

      ENDDO

      RETURN
      END
