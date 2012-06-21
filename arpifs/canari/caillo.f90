      SUBROUTINE CAILLO( KTYPO , KTYPM , PLAT , PLON , KSELECT )
!--------------------------------------------------------------------
!  DK CAILLO : selection des observations
!  ---------
!  auteur       : Ph. Caille   04/90
!  modification : Ph. Caille   05/93  passage du FOC au CMAFOC
!                              03/96  passage du CMAFOC au CMAFOC
!--------------------------------------------------------------------

      USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,
     &            NABSCD   ,NSHRED   ,NATSHS   ,NSYRCD   ,NAIREP   ,
     &            NAIRCD   ,NAMDAR   ,NACARS   ,NSATOB   ,NSST     ,
     &            NDRIBU   ,NDRBCD   ,NBATHY   ,NTESAC   ,NTEMP    ,
     &            NLDTCD   ,NSHTCD   ,NTDROP   ,NMBTMP   ,NSIMTE   ,
     &            NPILOT   ,NLDPCD   ,NSHPCD   ,NWPPCD   ,NSATEM   ,
     &            NSTMCD   ,NGTHR1   ,NGTHR2   ,NGTHRB   ,NPAOB    ,
     &            NPABCD   ,NSCATT   ,NSCAT1   ,NSCAT2   ,NSCAT3   ,
     &            NRARAD   ,NRARA1
      USE QACOBS   , ONLY : OBNLAT   ,OBSLAT   ,OBWLON   ,OBELON
      USE QACTDO   , ONLY : LADSY1   ,LADSY2   ,LADSY3   ,LADSY4   ,
     &            LADAI1   ,LADAI2   ,LADAI3   ,LADSB1   ,LADSB2   ,
     &            LADSB3   ,LADSB4   ,LADSB5   ,LADDR1   ,LADDR2   ,
     &            LADDR3   ,LADDR4   ,LADTP1   ,LADTP2   ,LADPL1   ,
     &            LADPL2   ,LADST1   ,LADST2   ,LADST3   ,LADPB1   ,
     &            LADSC1   ,LADRA1

#ifdef DOC

!  Sous-programme amont : CASTRO
!  --------------------
!  Sous-programmes aval : 
!  --------------------
!  COMMON utilises      : YOMOBS - YOMCOCTP - QACTDO - QACOBS
!  ---------------

!--------------------------------------------------------------------
#endif
      IMPLICIT  LOGICAL(L)

#include "fcobs.h"

      IMES  = 0
      IZONE = 0

!--------------------------------------------------------------------

!  - 1 -  Selection en fonction du type de message
!         ----------------------------------------

!  - 1.1 -  Categorie NSYNOP
!           ----------------

      IF ( KTYPO.EQ.NSYNOP ) THEN

        IF (( (KTYPM.EQ.NSRSCD.OR.KTYPM.EQ.NATSCD).AND.LADSY1 ).OR.
     &   ( (KTYPM.EQ.NSHSCD.OR.KTYPM.EQ.NABSCD.OR.
     &   KTYPM.EQ.NSHRED.OR.KTYPM.EQ.NATSHS).AND.LADSY2 ).OR.
     &   ( KTYPM.EQ.NSYRCD.AND.LADSY3 ) .OR. LADSY4 )
     &   IMES = 1

!  - 1.2 -  Categorie NAIREP
!           ----------------

      ELSEIF ( KTYPO.EQ.NAIREP ) THEN

        IF ( ( KTYPM.EQ.NAIRCD.AND.LADAI1 ) .OR.
     &   ( KTYPM.EQ.NAMDAR.AND.LADAI2 ) .OR.
     &   ( KTYPM.EQ.NACARS.AND.LADAI3 )      ) IMES = 1

!  - 1.3 -  Categorie NSATOB
!           ----------------

      ELSEIF ( KTYPO.EQ.NSATOB ) THEN

        IF ( ( KTYPM.EQ.1.AND.LADSB1 ) .OR.
     &   ( KTYPM.EQ.2.AND.LADSB2 ) .OR.
     &   ( KTYPM.EQ.3.AND.LADSB3 ) .OR.
     &   ( KTYPM.EQ.4.AND.LADSB4 ) .OR.
     &   LADSB5        ) IMES = 1

!  - 1.4 -  Categorie NDRIBU
!           ----------------

      ELSEIF ( KTYPO.EQ.NDRIBU ) THEN

        IF ( ( KTYPM.EQ.NDRBCD.AND.LADDR1 ) .OR.
     &   ( KTYPM.EQ.NBATHY.AND.LADDR2 ) .OR.
     &   ( KTYPM.EQ.NTESAC.AND.LADDR3 ) .OR.
     &   ( KTYPM.EQ.NSST  .AND.LADDR4 )      ) IMES = 1

!  - 1.5 -  Categorie NTEMP
!           ---------------

      ELSEIF ( KTYPO.EQ.NTEMP ) THEN

        IF ( ( (KTYPM.EQ.NLDTCD.OR.KTYPM.EQ.NSHTCD.OR.
     &   KTYPM.EQ.NTDROP.OR.KTYPM.EQ.NMBTMP).AND.LADTP1 )
     &   .OR. (KTYPM.EQ.NSIMTE.AND.LADTP2) ) IMES = 1

!  - 1.6 -  Categorie NPILOT
!           ----------------

      ELSEIF ( KTYPO.EQ.NPILOT ) THEN

        IF ( ( (KTYPM.EQ.NLDPCD.OR.KTYPM.EQ.NSHPCD).AND.LADPL1 )
     &   .OR. (KTYPM.EQ.NWPPCD.AND.LADPL2) ) IMES = 1

!  - 1.7 -  Categorie NSATEM
!           ----------------

      ELSEIF ( KTYPO.EQ.NSATEM ) THEN

        IF ( ( KTYPM.EQ.NSTMCD.AND.LADST1 ) .OR.
     &       ( (KTYPM.EQ.NGTHR1.OR.KTYPM.EQ.NGTHR2).AND.LADST2 ) .OR.
     &       ( KTYPM.EQ.NGTHRB.AND.LADST3 )      ) IMES = 1

!  - 1.8 -  Categorie NPAOB
!           ---------------

      ELSEIF ( KTYPO.EQ.NPAOB ) THEN

        IF ( KTYPM.EQ.NPABCD.AND.LADPB1 ) IMES = 1

!  - 1.9 -  Categorie NSCATT
!           ----------------

      ELSEIF ( KTYPO.EQ.NSCATT ) THEN

        IF ( ( KTYPM.EQ.NSCAT1 .OR. KTYPM.EQ.NSCAT2 .OR.
     &   KTYPM.EQ.NSCAT3 ) .AND. LADSC1 ) IMES = 1

!  - 1.10 -  Categorie NRARAD
!            ----------------

      ELSEIF ( KTYPO.EQ.NRARAD ) THEN

        IF ( KTYPM.EQ.NRARA1.AND.LADRA1 ) IMES = 1

      ENDIF

!--------------------------------------------------------------------

!  - 2 -  Selection en fonction de la zone geographique
!         ---------------------------------------------

      ZLON = PLON

      IF ( ZLON.LT.-180. ) ZLON = ZLON +
     &                            ( ( INT(-180.-ZLON)/360 ) + 1 ) * 360.
      IF ( ZLON.GT. 180. ) ZLON = ZLON - 
     &                            ( ( INT(ZLON-180.)/360 ) + 1 ) * 360.

      IF ( PLAT.LE.OBNLAT .AND. PLAT.GE.OBSLAT .AND.
     &     ZLON.GE.OBWLON .AND. ZLON.LE.OBELON       ) IZONE = 1

!--------------------------------------------------------------------

!  - 3 -  Selection definitive
!         --------------------

      KSELECT = IMES * IZONE

!--------------------------------------------------------------------
      RETURN
      END SUBROUTINE CAILLO
