      SUBROUTINE SUSEPFCE (KGL1,KGL2,KNUMB,KSTGLO,PGM,PFGMWNE)

!      SUSEPFCE - Modifies the background errors to have a prescribed
!                 global mean profile and (optionally) to be seperable.

!     Arguments :
!     -----------
!     Input:
!       KGL1, KGL2 - first and last latitude of computations
!       KNUMB - number of elements for which computations
!               are performed (used in message passing version)
!       KSTGLO - global offset
!       PGM    - map factor
!       PFGMWNE - horizontal pattern of background error

!     Implicit output:
!       Background errors

!     Author:  M.Fisher  *ECMWF*
!     -------

!     Modifications:
!     --------------
!       E. Holm   : 97-11-28 Included ozone

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGSA    ,NFLEVG   ,NPROMA   ,LSPO3
      USE YOMCT0   , ONLY : LMESSP
      USE YOMJG    , ONLY : LIOFCE   ,L3DBGERR ,LSTABAL  ,NFCEMVO  ,
     &            NFCEMZ   ,NFCEMTU  ,NFCEMD   ,NFCEMO3  ,FCEMN    ,
     &            FCEIMN   ,NIOFCE   ,NOFCEF   ,NPCKFFCE ,NEXPBFCE ,
     &            FCEMNPU
      USE YOMSC2   , ONLY : NDIST    ,NDIEND   ,NCIST    ,NCIEND   ,
     &            NLATPBF
      USE YOMFCEB  , ONLY : NLENFCEB ,NFCEBVO  ,NFCEBZ   ,NFCEBQ   ,
     &            NFCEBTU  ,NFCEBD   ,NFCEBO3  ,NFCEBSPU ,FCEBUF   ,
     &            NSTAFCEB

      IMPLICIT LOGICAL (L)


      REAL PFGMWNE(NPROMA),PGM(NPROMA)

      REAL,TARGET  :: ZFCE   (NPROMA,NOFCEF)
      REAL,POINTER :: ZFCEVO (:,:)
      REAL,POINTER :: ZFCEHGT(:,:)
      REAL,POINTER :: ZFCEQ  (:,:)
      REAL,POINTER :: ZFCETU (:,:)
      REAL,POINTER :: ZFCED  (:,:)
      REAL,POINTER :: ZFCEO3 (:,:)
      REAL,POINTER :: ZFCESPU(:)

      INTERFACE
#include "sc2rdg.h"
#include "sc2wrg.h"
      END INTERFACE

!     ------------------------------------------------------------------

      IF (LMESSP) THEN
        IST   = 1
        IEND  = KNUMB
        ISTC  = 1
        IENDC = KNUMB
      ELSE
        IST   = NDIST(KGL1)
        IEND  = NDIEND(KGL2)
        ISTC  = NCIST(KGL1)
        IENDC = NCIEND(KGL2)
      ENDIF

      IPCT = NLATPBF(KGL1)

      CALL SC2RDG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,
     & FCEBUF,NLENFCEB,NSTAFCEB(IPCT),KSTGLO,LIOFCE,
     & ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

      IF (LSTABAL) THEN
        ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
        ZFCED   => ZFCE(:,NFCEBD +1:NFCEBD +NFLEVG)
        ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)
        ZFCETU  => ZFCE(:,NFCEBTU+1:NFCEBTU+NFLEVG)
        IF (LSPO3) ZFCEO3  => ZFCE(:,NFCEBO3+1:NFCEBO3+NFLEVG)
        ZFCESPU => ZFCE(:,NFCEBSPU+1)
      ELSE
        ZFCEVO  => ZFCE(:,NFCEBVO+1:NFCEBVO+NFLEVG)
        ZFCEHGT => ZFCE(:,NFCEBZ +1:NFCEBZ +NFLEVG)
        ZFCEQ   => ZFCE(:,NFCEBQ +1:NFCEBQ +NFLEVG)
      ENDIF


!     *    1.    Separation of Background Errors

      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          IF (L3DBGERR) THEN
            ZFCEVO(JROF,JLEV) = ZFCEVO(JROF,JLEV)
     &                         *FCEMN(JLEV,NFCEMVO)/FCEIMN(NFCEBVO+JLEV)
          ELSE
            ZFCEVO(JROF,JLEV) = PFGMWNE(JROF)*FCEMN(JLEV,NFCEMVO)
          ENDIF
        ENDDO
      ENDDO

      IF (LSTABAL) THEN
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            IF (L3DBGERR) THEN
              ZFCED(JROF,JLEV) = ZFCED(JROF,JLEV)
     &                          *FCEMN(JLEV,NFCEMD)/FCEIMN(NFCEBD+JLEV)
              ZFCETU(JROF,JLEV) = ZFCETU(JROF,JLEV)
     &                        *FCEMN(JLEV,NFCEMTU)/FCEIMN(NFCEBTU+JLEV)
            ELSE
              ZFCED (JROF,JLEV) = PFGMWNE(JROF)*FCEMN(JLEV,NFCEMD)
              ZFCETU(JROF,JLEV) = PFGMWNE(JROF)*FCEMN(JLEV,NFCEMTU) 
            ENDIF
          ENDDO
        ENDDO
        IF (LSPO3) THEN
          DO JLEV=1,NFLEVG
            DO JROF=IST,IEND
              IF (L3DBGERR) THEN
                ZFCEO3(JROF,JLEV) = ZFCEO3(JROF,JLEV)
     &                         *FCEMN(JLEV,NFCEMO3)/FCEIMN(NFCEBO3+JLEV)
              ELSE
                ZFCEO3(JROF,JLEV) = PFGMWNE(JROF)*FCEMN(JLEV,NFCEMO3)
              ENDIF
            ENDDO
          ENDDO
        ENDIF

        DO JROF=IST,IEND
          IF (L3DBGERR) THEN
            ZFCESPU(JROF) = ZFCESPU(JROF)*FCEMNPU/FCEIMN(NFCEBSPU+1)
          ELSE
            ZFCESPU(JROF) = PFGMWNE(JROF)*FCEMNPU
          ENDIF
        ENDDO
      ELSE
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            IF (L3DBGERR) THEN
              ZFCEHGT(JROF,JLEV) = ZFCEHGT(JROF,JLEV)
     &                          *FCEMN(JLEV,NFCEMZ)/FCEIMN(NFCEBZ+JLEV)
            ELSE
              ZFCEHGT(JROF,JLEV) = PFGMWNE(JROF)*FCEMN(JLEV,NFCEMZ) 
            ENDIF
          ENDDO
        ENDDO
      ENDIF

!*    2.    Map Factor

      DO JLEV=1,NFLEVG
        DO JROF=IST,IEND
          ZFCEVO(JROF,JLEV) =  ZFCEVO(JROF,JLEV)/PGM(JROF)**2
        ENDDO
      ENDDO

      IF (LSTABAL) THEN
        DO JLEV=1,NFLEVG
          DO JROF=IST,IEND
            ZFCED (JROF,JLEV) =  ZFCED (JROF,JLEV)/PGM(JROF)**2
          ENDDO
        ENDDO
      ENDIF

      CALL SC2WRG(NPROMA,IPCT,NOFCEF,NIOFCE,NDGSA,
     &   FCEBUF,NLENFCEB,NSTAFCEB(IPCT),KSTGLO,LIOFCE,
     &   ISTC,IENDC,NPCKFFCE,NEXPBFCE,ZFCE)

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE SUSEPFCE
