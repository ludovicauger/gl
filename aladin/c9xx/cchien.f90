      SUBROUTINE CCHIEN(CLNOCA,KFILE,KINF)
!****--------------------------------------------------------------------------
!****  DK CCHIEN : LEARN GEOMETRY FROM THE GIVEN NAMELIST AND CALL ECHIEN 
!****     ------    
!****  Auteurs :  S.ISSARA and R.AJJAJI  27/06/95  
!****            
!****--------------------------------------------------------------------------
!  BUT : LEARN GEOMETRY FROM THE GIVEN NAMELIST AND CALL ECHIEN 

!  ROUTINE APPELANTE :    *CAISSE*-*RELNEW*-*SUGRCLIA* ...
!  -----------------

!  SOUS-PROGRAMME APPELE :  ECHIEN 
!  ---------------------

!  ARGUMENT D'ENTREE :
!  -----------------
!     Explicite :  CLNOCA    ... Name of the cadre
!                  KINF      ... Key:
!                                  -2 ==> Reduced checking for orography
!                                  -1 ==> Minimum checks for climate file
!                                  and call abort;
!                                   0 ==> Check and call abort;  
!                                   1 ==> Simply gives back full information
!                  KFILE     ... Number of logical unit assigned 

!     Implicite :  

!  ARGUMENT DE SORTIE :
!  ------------------
!     Explicite : 
!     Implicite : 
!     Modifications.
!    ----------------
!       J. Boutahar : 95-12-15 Introduction a NEDOM variable
!       D. Giard    : 97-03-13 Reduced checking for orography
!****--------------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGLG    ,NDLON    ,NFLEVG   ,NMSMAX   ,
     &            NSMAX    ,NDGUNG   ,NDGUXG   ,NDLUNG   ,NDLUXG
      USE YOMLUN   , ONLY : NULOUT
      USE YOMGEM   , ONLY : VALH     ,VBH      ,VP00
      USE YEMDIM   , ONLY : NBZONG   ,NBZONL   ,NEDOM
      USE YEMGEO   , ONLY : NROTEQ   ,NSOTRP   ,NGIV0    ,ERPK     ,
     &            ELONR    ,ELATR    ,ELON1    ,ELAT1    ,ELON2    ,
     &            ELAT2    ,ELON0    ,ELAT0    ,EDELX    ,EDELY    ,
     &            ELX      ,ELY      ,EXWN     ,EYWN     ,EBETA    ,LMAP

      IMPLICIT LOGICAL (L)



      CHARACTER *16 CLNOCA 
      INTEGER I2NOZP(NDGLG)
      INTEGER I2NLOP((NDGLG+1)/2)
      REAL    Z2SINLA((NDGLG+1)/2)
      REAL    ZVALH(0:100),ZVBH(0:100)


!*       1.Learn Geometry of ALADIN domain From the Given Namelist

      I2NOZP=0.
      Z2SINLA=0.
      I2NLOP=0
      ZVALH=0.
      ZVBH=0.

!*       2. Read file geometry from cadre (case KINF=-2)

      IF (KINF.EQ.-2) THEN
        CALL FACIES(CLNOCA,ITYPTR,ZSLAPO,ZCLOPO,ZSLOPO,ZCODIL,ITRONC,
     &              INLATI,INXLON,I2NLOP,I2NOZP,Z2SINLA,INIVER,ZREF,
     &              ZVALH,ZVBH,.FALSE.)

        IF (I2NLOP(2).EQ.0) KINF=-3
        ZBETA = ZSLAPO
      ENDIF

!*       3. Read model geometry

      Z2SINLA(1)  = REAL(NROTEQ)
      Z2SINLA(2)  = ELONR
      Z2SINLA(3)  = ELATR
      Z2SINLA(4)  = ELON1
      Z2SINLA(5)  = ELAT1
      Z2SINLA(6)  = ELON2
      Z2SINLA(7)  = ELAT2
      Z2SINLA(8)  = ELON0
      Z2SINLA(9)  = ELAT0
      Z2SINLA(10) = ERPK
      Z2SINLA(11) = REAL(NSOTRP)
      Z2SINLA(12) = REAL(NGIV0)
      Z2SINLA(13) = ELX
      Z2SINLA(14) = ELY
      Z2SINLA(15) = EDELX
      Z2SINLA(16) = EDELY
      Z2SINLA(17) = EXWN
      Z2SINLA(18) = EYWN

      I2NLOP(1) = 10
      I2NLOP(3) = NDLUNG
      I2NLOP(4) = NDLUXG
      I2NLOP(5) = NDGUNG
      I2NLOP(6) = NDGUXG
!  Some fields are not checked if KINF=-2 (e.g. C/I/E partition)
      IF (KINF.GT.-2) THEN
        I2NLOP(2) = NEDOM
        I2NLOP(7) = NBZONL
        I2NLOP(8) = NBZONG
        ZBETA = EBETA
      ENDIF

!*       4. Check

      ZEPS=1E-6
      IINF = MAX(KINF,-1)

      CALL ECHIEN(CLNOCA,KFILE,NMSMAX,LMAP,
     &        NSMAX,NDGLG,NDLON,I2NLOP,I2NOZP,Z2SINLA,
     &        ZBETA,NFLEVG,VP00,VALH,VBH,IINF,
     &        ZEPS,NULOUT)

      RETURN
      END SUBROUTINE CCHIEN
