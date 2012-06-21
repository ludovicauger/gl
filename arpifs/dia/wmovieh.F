      SUBROUTINE WMOVIEH

!**** *WMOVIEH* -

!     Purpose.
!     --------
!        Write Header of movies file

!**   Interface.
!     ----------
!        *CALL* *WMOVIEH


!     Method.
!     -------
!        See documentation


!     Author.
!     -------
!        Pascal Lamboley *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 92-10-08
!        Modified : 97-08-06 P. Lamboley : Harpe format 4.2
!        Modified : 98-03-13 VALPARAISO
!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NDGUNG   ,NDGUXG   ,
     &            NDLUNG   ,NDLUXG   ,NFLEVG   ,NSMAX    ,
     &            NDGSAG   ,NDGENG
      USE YOMCT0   , ONLY : LELAM    ,LCRAYPVP
      USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,RMUCEN   ,RLOCEN   ,
     &            RSTRET
      USE YOMLEG   , ONLY : RLATIG
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,EBETA    ,LMAP
      USE YOMCST   , ONLY : RA

      IMPLICIT LOGICAL (L)
      CHARACTER CLCOMM*30, CLMOD*4, CLSHELL*37

      IF (LCRAYPVP) THEN
        Write (CLSHELL,'(''assign -a fort.'',I2,
     &                 '' -F f77 -N ieee u:'',I2)') npppsh,npppsh
        IC=ISHELL(CLSHELL)
        Write (NulOut,*) 'WMOVIEH : ', CLSHELL
      ENDIF

      Write (NulOut,*) 'WMOVIEH : Writing header, unit=',npppsh

      IF (.NOT.LELAM) THEN
        CLMOD='ARP '
        IUSED=1
        IVERS=42
        CALL WRIMOVARP(IVERS, CLMOD, IUSED,NINDAT,NSSSSS,NSTTYP,RSTRET,
     &              RLOCEN,RMUCEN,NDLON,NDGLG,NSMAX,NFLEVG,
     &              RLATIG,NLOENG,NDGSAG,NDGENG,NpppSh)
      ELSE
        CLMOD='ALA '
        IUSED=0
        IVERS=42
        IDEB=NDLUXG-NDLUNG+1
        IFIN=NDGUXG-NDGUNG+1

        CALL WRIMOVALD(IVERS, CLMOD, IUSED,NINDAT,NSSSSS,NSTTYP,
     &           NSMAX,NFLEVG,IDEB,IFIN,LMAP,NROTEQ,NSOTRP,NGIV0,
     &           ERPK,ELONR,ELATR,EBETA,ELON0,ELAT0,
     &           ELON1,ELAT1,ELON2,ELAT2,RA,NpppSh)

      ENDIF

      RETURN
      END SUBROUTINE WMOVIEH

