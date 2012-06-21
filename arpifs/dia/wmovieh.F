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

!     ------------------------------------------------------------------


      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH
      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NDGUN    ,NDGUX    ,
     &            NDLUN    ,NDLUX    ,NFLEV    ,NFLEVG   ,NSMAX
      USE YOMCT0   , ONLY : LELAM
      USE YOMGEM   , ONLY : NLOENG   ,NSTTYP   ,RMUCEN   ,RLOCEN   ,
     &            RSTRET
      USE YOMLEG   , ONLY : RLATIG
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,EBETA    ,LMAP
      USE YOMCST   , ONLY : RA

      IMPLICIT LOGICAL (L)
      INTEGER IWSTEP,IWLEV
      REAL ZWSTEP
      CHARACTER CLCOMM*30, CLMOD*4, CLSHELL*37

      Write (CLSHELL,'(''assign -a fort.'',I2,
     &                 '' -F f77 -N ieee u:'',I2)') npppsh,npppsh
      IC=ISHELL(CLSHELL)
      Write (NulOut,*) 'WMOVIEH : ', CLSHELL
      Write (NulOut,*) 'WMOVIEH : Writing header, unit=',npppsh

      IF (.NOT.LELAM) THEN
        CLMOD='ARP '
        IUSED=1
        IVERS=42
        Write (NpppSh) IVERS, CLMOD, IUSED
        Write (NpppSh) NINDAT,NSSSSS,
     &                 NSTTYP,RSTRET,RLOCEN,RMUCEN,
     &                 NDLON,NDGLG,NSMAX,NFLEVG
!     * Latitudes of gaussian grid
        Write (NpppSh) (RLATIG(JLat),JLat=1,Ndglg)
!     * Number of points par latitude
        Write (NpppSh) (NLOENG(JLat),JLat=1,Ndglg)
      ELSE
        CLMOD='ALA '
        IUSED=0
        IVERS=42
        Write (NpppSh) IVERS, CLMOD, IUSED
        Write (NpppSh) NINDAT,NSSSSS,
     &                 NSTTYP,NSMAX,NFLEV,
     &                 NDLUX-NDLUN+1,NDGUX-NDGUN+1,
     &                 LMAP,NROTEQ,NSOTRP,NGIV0,ERPK,
     &                 ELONR,ELATR,EBETA,ELON0,ELAT0,
     &                 ELON1,ELAT1,ELON2,ELAT2,RA
      ENDIF

      RETURN
      END SUBROUTINE WMOVIEH

