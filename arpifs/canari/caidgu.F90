SUBROUTINE CAIDGU(YDDIMV)
!****-------------------------------------------------------------------
!****   CAIDGU : Impression des moyennes, ecart-types et extrema
!****   ------
!****   Auteur :    V.Casse   03/93
!****-------------------------------------------------------------------

!**  But : Calcul final et impression des moyennes, ecart-types et
!**  ---   extrema avec leur localisation.

!**  Arguments d'entree   : neant
!**  ------------------
!**  Arguments de sortie  : neant
!**  -------------------
!**  Sous-programme amont : CANARI
!**  --------------------
!**  Sous-programmes aval : neant
!**  --------------------
!**  COMMON utilises      : YOMDIM  YOMLUN  YOMCT0  YOMMP  YOMANCS
!**  ---------------        QAPDGU

!**  Algorithme : on dispose des elements calcules en multitache, on calcule
!**  ----------   moyenne, ecart-type ainsi que les extrema en MONOTACHE !
!**               idem en memoire distribuee (globalisation des resultats)

!**  Modifications :  
!**  -------------
!**      R. El Khatib 08-Aug-2011 Ensure bit-reproductibility with MPI.
!    R. El Khatib 08-Aug-20011 : management of relative extrema : we select the
!                 smallest pair (lat,lon) in order to ensure bit-reproductibility
!    T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!    K. Yessad (July 2014): Rename some variables.
!    O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!****-------------------------------------------------------------------

USE YOMDIMV  , ONLY : TDIMV
USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NTASKS_CANARI
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMTAG   , ONLY : MTAGGSUM
USE YOMANCS  , ONLY : RDEGREES
USE QAPDGU   , ONLY : JPNUMAX  ,NBPOINT  ,RMOY1    ,RMOY2    ,&
 & RMIN     ,RMAX     ,RPLACE   ,NBNIV    ,CNAME  
USE MPL_MODULE, ONLY : MPL_SEND, MPL_RECV

!-----------------------------------------------------------------------

IMPLICIT NONE
TYPE(TDIMV), INTENT(INOUT) :: YDDIMV
INTEGER(KIND=JPIM) :: IPOIN(JPNUMAX), IZPOIN(JPNUMAX)
REAL(KIND=JPRB) ::    ZMOY1(YDDIMV%NFLEVG,JPNUMAX), ZMOY2(YDDIMV%NFLEVG,JPNUMAX)
REAL(KIND=JPRB) ::    ZMIN(YDDIMV%NFLEVG,JPNUMAX), ZMAX(YDDIMV%NFLEVG,JPNUMAX)
REAL(KIND=JPRB) ::    ZLACE(YDDIMV%NFLEVG,JPNUMAX,4), ZZLACE(YDDIMV%NFLEVG,JPNUMAX,4)
REAL(KIND=JPRB) ::    ZZMOY1(YDDIMV%NFLEVG,JPNUMAX), ZZMOY2(YDDIMV%NFLEVG,JPNUMAX)
REAL(KIND=JPRB) ::    ZZMIN(YDDIMV%NFLEVG,JPNUMAX), ZZMAX(YDDIMV%NFLEVG,JPNUMAX)

INTEGER(KIND=JPIM) :: IERR, ITAG1,ITAG2, ITAG3, ITAG4, ITAG5, ITAG6, IROC
INTEGER(KIND=JPIM) :: JROC, JTASK, JZ, JNUM, ITAG7, ITAG8, ITAG9 
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!-----------------------------------------------------------------------

#include "abor1.intfb.h"

!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CAIDGU',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDDIMV%NFLEVG)
!-----------------------------------------------------------------------

!**---------------------------------------------------------------------
!**  - 1 - Globalisation des resultats si memoire non distribuee.
!**        -----------------------------------------------------

!*     2.1   initialisations

  IPOIN(:) = 0
  ZMOY1(:,:) = 0.0_JPRB
  ZMOY2(:,:) = 0.0_JPRB
  ZMIN (:,:) = +1.E+12_JPRB
  ZMAX (:,:) = -1.E+12_JPRB
  ZLACE(:,:,:) = 99.99_JPRB

!*     2.2   nombre de donnees

  DO JTASK = 1 , NTASKS_CANARI
    DO JNUM = 1 , JPNUMAX
      IPOIN(JNUM) = IPOIN(JNUM) + NBPOINT(JNUM,JTASK)
    ENDDO
  ENDDO

!*     2.3   moments du premier et second ordre + extrema et localisation en radians

  DO JTASK = 1 , NTASKS_CANARI
    DO JNUM = 1 , JPNUMAX
!DIR$ SHORTLOOP
      DO JZ = 1 , NBNIV(JNUM)
        ZMOY1(JZ,JNUM) = ZMOY1(JZ,JNUM) + RMOY1(JZ,JNUM,JTASK)
        ZMOY2(JZ,JNUM) = ZMOY2(JZ,JNUM) + RMOY2(JZ,JNUM,JTASK)

        IF (RMIN(JZ,JNUM,JTASK)  <  ZMIN(JZ,JNUM)) THEN
          ZMIN(JZ,JNUM) = RMIN(JZ,JNUM,JTASK)
          ZLACE(JZ,JNUM,1) = RPLACE(JZ,1,JNUM,JTASK)
          ZLACE(JZ,JNUM,2) = RPLACE(JZ,2,JNUM,JTASK)
        ELSEIF (RMIN(JZ,JNUM,JTASK) == ZMIN(JZ,JNUM)) THEN
          IF (RPLACE(JZ,1,JNUM,JTASK) == ZLACE(JZ,JNUM,1)) THEN
            ZLACE(JZ,JNUM,2) = MIN(ZLACE(JZ,JNUM,2),RPLACE(JZ,2,JNUM,JTASK))
          ELSE
            ZLACE(JZ,JNUM,1) = MIN(ZLACE(JZ,JNUM,1),RPLACE(JZ,1,JNUM,JTASK))
            IF (ZLACE(JZ,JNUM,1) == RPLACE(JZ,1,JNUM,JTASK)) THEN
              ZLACE(JZ,JNUM,2) = RPLACE(JZ,2,JNUM,JTASK)
            ENDIF
          ENDIF
        ENDIF

        IF (RMAX(JZ,JNUM,JTASK)  >  ZMAX(JZ,JNUM)) THEN
          ZMAX(JZ,JNUM) = RMAX(JZ,JNUM,JTASK)
          ZLACE(JZ,JNUM,3) = RPLACE(JZ,3,JNUM,JTASK)
          ZLACE(JZ,JNUM,4) = RPLACE(JZ,4,JNUM,JTASK)
        ELSEIF (RMAX(JZ,JNUM,JTASK) == ZMAX(JZ,JNUM)) THEN
          IF (RPLACE(JZ,3,JNUM,JTASK) == ZLACE(JZ,JNUM,3)) THEN
            ZLACE(JZ,JNUM,4) = MIN(ZLACE(JZ,JNUM,4),RPLACE(JZ,4,JNUM,JTASK))
          ELSE
            ZLACE(JZ,JNUM,3) = MIN(ZLACE(JZ,JNUM,3),RPLACE(JZ,3,JNUM,JTASK))
            IF (ZLACE(JZ,JNUM,3) == RPLACE(JZ,3,JNUM,JTASK)) THEN
              ZLACE(JZ,JNUM,4) = RPLACE(JZ,4,JNUM,JTASK)
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDDO


!**---------------------------------------------------------------------
!**  - 2 - Globalisation des resultats si memoire distribuee.
!**        -------------------------------------------------

  ITAG1=MTAGGSUM+JPNUMAX+1
  ITAG2=ITAG1+1
  ITAG3=ITAG2+1
  ITAG4=ITAG3+1
  ITAG5=ITAG4+1
  ITAG6=ITAG5+1
  ITAG7=ITAG6+1
  ITAG8=ITAG7+1
  ITAG9=ITAG8+1

!*     2.1   envoi resultat local au processeur 1

  IF (MYPROC /= 1) THEN

    CALL MPL_SEND(IPOIN(:),KDEST=1,KTAG=ITAG1,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi IPOIN')
    CALL MPL_SEND(ZMOY1(:,:),KDEST=1,KTAG=ITAG2,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi ZMOY1')
    CALL MPL_SEND(ZMOY2(:,:),KDEST=1,KTAG=ITAG3,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi ZMOY2')
    CALL MPL_SEND(ZMIN(:,:),KDEST=1,KTAG=ITAG4,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi ZMIN')
    CALL MPL_SEND(ZMAX(:,:),KDEST=1,KTAG=ITAG5,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi ZMAX')
    CALL MPL_SEND(ZLACE(:,:,1),KDEST=1,KTAG=ITAG6,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi ZLACE -1')
    CALL MPL_SEND(ZLACE(:,:,2),KDEST=1,KTAG=ITAG7,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi ZLACE -2')
    CALL MPL_SEND(ZLACE(:,:,3),KDEST=1,KTAG=ITAG8,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi ZLACE -3')
    CALL MPL_SEND(ZLACE(:,:,4),KDEST=1,KTAG=ITAG9,KERROR=IERR,CDSTRING='CAIDGU:')
    IF (IERR < 0) CALL ABOR1(' CAIDGU: pb envoi ZLACE -4')

  ELSE

!*     2.2   regroupement resultat

    DO JROC = 2 , NPROC
      IROC=JROC
      CALL MPL_RECV(IZPOIN(:),KTAG=ITAG1,KFROM=IROC,CDSTRING='CAIDGU:')
      IPOIN(:)=IPOIN(:)+IZPOIN(:)
      CALL MPL_RECV(ZZMOY1(:,:),KTAG=ITAG2,KFROM=IROC,CDSTRING='CAIDGU:')
      ZMOY1(:,:)=ZMOY1(:,:)+ZZMOY1(:,:)
      CALL MPL_RECV(ZZMOY2(:,:),KTAG=ITAG3,KFROM=IROC,CDSTRING='CAIDGU:')
      ZMOY2(:,:)=ZMOY2(:,:)+ZZMOY2(:,:)
      CALL MPL_RECV(ZZMIN(:,:),KTAG=ITAG4,KFROM=IROC,CDSTRING='CAIDGU:')
      CALL MPL_RECV(ZZMAX(:,:),KTAG=ITAG5,KFROM=IROC,CDSTRING='CAIDGU:')
      CALL MPL_RECV(ZZLACE(:,:,1),KTAG=ITAG6,KFROM=IROC,CDSTRING='CAIDGU:')
      CALL MPL_RECV(ZZLACE(:,:,2),KTAG=ITAG7,KFROM=IROC,CDSTRING='CAIDGU:')
      CALL MPL_RECV(ZZLACE(:,:,3),KTAG=ITAG8,KFROM=IROC,CDSTRING='CAIDGU:')
      CALL MPL_RECV(ZZLACE(:,:,4),KTAG=ITAG9,KFROM=IROC,CDSTRING='CAIDGU:')
      DO JNUM = 1 , JPNUMAX
        DO JZ = 1 , NBNIV(JNUM)
          IF (ZZMIN(JZ,JNUM)  <  ZMIN(JZ,JNUM)) THEN
            ZMIN(JZ,JNUM) = ZZMIN(JZ,JNUM)
            ZLACE(JZ,JNUM,1) = ZZLACE(JZ,JNUM,1)
            ZLACE(JZ,JNUM,2) = ZZLACE(JZ,JNUM,2)
          ELSEIF (ZZMIN(JZ,JNUM) == ZMIN(JZ,JNUM)) THEN
            IF (ZZLACE(JZ,JNUM,1) == ZLACE(JZ,JNUM,1)) THEN
              ZLACE(JZ,JNUM,2) = MIN(ZLACE(JZ,JNUM,2),ZZLACE(JZ,JNUM,2))
            ELSE
              ZLACE(JZ,JNUM,1) = MIN(ZLACE(JZ,JNUM,1),ZZLACE(JZ,JNUM,1)) 
              IF (ZLACE(JZ,JNUM,1) == ZZLACE(JZ,JNUM,1)) THEN
                ZLACE(JZ,JNUM,2) = ZZLACE(JZ,JNUM,2)
              ENDIF
            ENDIF
          ENDIF
          IF (ZZMAX(JZ,JNUM)  >  ZMAX(JZ,JNUM)) THEN
            ZMAX(JZ,JNUM) = ZZMAX(JZ,JNUM)
            ZLACE(JZ,JNUM,3) = ZZLACE(JZ,JNUM,3)
            ZLACE(JZ,JNUM,4) = ZZLACE(JZ,JNUM,4)
          ELSEIF (ZZMAX(JZ,JNUM) == ZMAX(JZ,JNUM)) THEN
            IF (ZZLACE(JZ,JNUM,3) == ZLACE(JZ,JNUM,3)) THEN
              ZLACE(JZ,JNUM,4) = MIN(ZLACE(JZ,JNUM,4),ZZLACE(JZ,JNUM,4))
            ELSE
              ZLACE(JZ,JNUM,3) = MIN(ZLACE(JZ,JNUM,3),ZZLACE(JZ,JNUM,3))
              IF (ZLACE(JZ,JNUM,3) == ZZLACE(JZ,JNUM,3)) THEN
                ZLACE(JZ,JNUM,4) = ZZLACE(JZ,JNUM,4)
              ENDIF
            ENDIF
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDIF


IF (MYPROC == 1) THEN

!**---------------------------------------------------------------------
!**  - 3 - Calcul moyenne et ecart type et localisation en degres.
!**        ------------------------------------------------------

  DO JNUM = 1 , JPNUMAX
!   si il y a eu des donnees ...
    IF (IPOIN(JNUM)  >  0) THEN
!DIR$ SHORTLOOP
      DO JZ = 1 , NBNIV(JNUM)
        ZMOY1(JZ,JNUM) = ZMOY1(JZ,JNUM) / IPOIN(JNUM)
        ZMOY2(JZ,JNUM) = SQRT &
         & (MAX(ZMOY2(JZ,JNUM)/IPOIN(JNUM)-ZMOY1(JZ,JNUM)**2,0.0_JPRB))  
        ZLACE(JZ,JNUM,1) = ZLACE(JZ,JNUM,1) * RDEGREES
        ZLACE(JZ,JNUM,2) = ZLACE(JZ,JNUM,2) * RDEGREES
        ZLACE(JZ,JNUM,3) = ZLACE(JZ,JNUM,3) * RDEGREES
        ZLACE(JZ,JNUM,4) = ZLACE(JZ,JNUM,4) * RDEGREES
      ENDDO
    ENDIF
  ENDDO

!**---------------------------------------------------------------------
!**  - 4 - Impressions.
!**        -----------

  DO JNUM = 1 , JPNUMAX
!   si il y a des niveaux demandes ...
    IF (NBNIV(JNUM)  >  0) THEN
      WRITE (NULOUT,901) CNAME(JNUM), IPOIN(JNUM)
!    si il y a eu des donnees ...
      IF (IPOIN(JNUM)  /=  0) THEN
        WRITE (NULOUT,902)
!DIR$ SHORTLOOP
        DO JZ = 1 , NBNIV(JNUM)
          WRITE(NULOUT,903) JZ, ZMOY1(JZ,JNUM), ZMOY2(JZ,JNUM),&
           & ZMIN(JZ,JNUM), ZLACE(JZ,JNUM,1), ZLACE(JZ,JNUM,2),&
           & ZMAX(JZ,JNUM), ZLACE(JZ,JNUM,3), ZLACE(JZ,JNUM,4)  
        ENDDO
        WRITE (NULOUT,904)
      ENDIF
    ENDIF
  ENDDO

ENDIF

901 FORMAT(/,' Renseignements fournis par CAIDGU pour le champ ',&
 & A16,' sur ',I6, ' points')  
902 FORMAT('  ----------------------------------------------',&
 & '------------------------------------------------',/,&
 & ' | niv.     moyenne    ecart-type     minimum   ',&
 & '  lat.     lon.      maximum     lat.     lon.  |',/,&
 & '  ----------------------------------------------',&
 & '------------------------------------------------')  
903 FORMAT(' |  ',I2,'  | ',E10.4,' | ',E10.4,' | ',E10.4,' | ',&
 & F6.2,' | ',F6.2,' | ',E10.4,' | ',F6.2,' | ',F6.2,' |')  
904 FORMAT('  ----------------------------------------------',&
 & '------------------------------------------------')  

!**---------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('CAIDGU',1,ZHOOK_HANDLE)
END SUBROUTINE CAIDGU
