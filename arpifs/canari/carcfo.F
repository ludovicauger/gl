      SUBROUTINE CARCFO
!-----------------------------------------------------------------------
!  DK CARCFO : Recopie du fichier d'observations a l'issue de CANARI
!  ---------
!  auteur        : Ph.Caille  01/92 
!  modifications : Ph.Caille  08/96  passage du cmafoc au cmafoc
!-----------------------------------------------------------------------

      USE YOMDIMO  , ONLY : NOBTOT
      USE YOMOBA   , ONLY : ROBSAR   ,MOBPNT
      USE YOMCMHDR , ONLY : NCMHLN   ,NCMBLN   ,NCMBFL   ,NCMBRIL  ,
     &            NCMOTP   ,NCMNLV
      USE YOMCMBDY , ONLY : NCMVNM   ,NCMPRL   ,NCMRBPIO
      USE YOMVNMB  , ONLY : NVNUMB
      USE YOMLUN   , ONLY : NULOUT
      USE YOMANCS  , ONLY : RMDI

#ifdef DOC
!  Sequence d'appel     : CALL CARCFO
!  ----------------
!  Sous-programme amont : CANARI
!  --------------------
!-----------------------------------------------------------------------
#endif
      IMPLICIT   LOGICAL(L)


#include "fcobs.h"

!-----------------------------------------------------------------------
!  - 1 -  Conversion des pressions ( Log P en P ).
!         ------------------------


      DO JO = 1 , NOBTOT
        IADO   = MOBPNT(JO)
        ILFW   = INTREA(ROBSAR(IADO+NCMBFL))
        ILRIW  = INTREA(ROBSAR(IADO+NCMBRIL))
        ICMHLN = INTREA(ROBSAR(IADO+NCMHLN))
        ICMBLN = INTREA(ROBSAR(IADO+NCMBLN))
        IOTP   = INTREA(ROBSAR(IADO+NCMOTP))
        INLV   = INTREA(ROBSAR(IADO+NCMNLV))
        DO JW = 1 , INLV
          IADW = IADO + ICMHLN + (JW-1)*ICMBLN
          IVNM = INTREA(ROBSAR(IADW+NCMVNM))
          IF ( ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO).NE.RMDI )
     &      ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO) =
     &         EXP( ROBSAR(IADW+ILFW+ILRIW+NCMRBPIO) )
          IF ( IVNM.EQ.NVNUMB(4) .AND. ROBSAR(IADW+NCMPRL).NE.RMDI ) 
     &      ROBSAR(IADW+NCMPRL) = NINT ( EXP(ROBSAR(IADW+NCMPRL)) )
        ENDDO
      ENDDO

!-----------------------------------------------------------------------
!  - 2 -  Recopie du fichier d'observations.
!         ---------------------------------


      CALL WRITEOBA(20,'CMAFOCF',1,1)

      WRITE (NULOUT,301)

 301  FORMAT(//,6X,23('*'),/,6X,'*   Debut de CARCFO   *',/,6X,23('*'),
     &       //,' Creation du fichier CMAFOCF ',//,6X,21('*'),/,6X,
     &       '*   Fin de CARCFO   *',/,6X,21('*'),//)

!-----------------------------------------------------------------------
      RETURN
      END SUBROUTINE CARCFO
