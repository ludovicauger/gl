SUBROUTINE CAILLO( KTYPO , KTYPM , PLAT , PLON , KSELECT )
!--------------------------------------------------------------------
!  DK CAILLO : selection des observations
!  ---------
!  auteur       : Ph. Caille   04/90
!  modification : Ph. Caille   05/93  passage du FOC au CMAFOC
!                              03/96  passage du CMAFOC au CMAFOC
!--------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCOCTP , ONLY : NSYNOP   ,NSRSCD   ,NATSCD   ,NSHSCD   ,&
            &NABSCD   ,NSHRED   ,NATSHS   ,NSYRCD   ,NAIREP   ,&
            &NAIRCD   ,NAMDAR   ,NACARS   ,NSATOB   ,NSST     ,&
            &NDRIBU   ,NDRBCD   ,NBATHY   ,NTESAC   ,NTEMP    ,&
            &NLDTCD   ,NSHTCD   ,NTDROP   ,NMBTMP   ,NSIMTE   ,&
            &NPILOT   ,NLDPCD   ,NSHPCD   ,NWPPCD   ,NSATEM   ,&
            &NSTMCD   ,NGTHR1   ,NGTHR2   ,NGTHRB   ,NPAOB    ,&
            &NPABCD   ,NSCATT   ,NSCAT1   ,NSCAT2   ,NSCAT3   ,&
            &NRARAD   ,NRARA1
USE QACOBS   , ONLY : OBNLAT   ,OBSLAT   ,OBWLON   ,OBELON
USE QACTDO   , ONLY : LADSY1   ,LADSY2   ,LADSY3   ,LADSY4   ,&
            &LADAI1   ,LADAI2   ,LADAI3   ,LADSB1   ,LADSB2   ,&
            &LADSB3   ,LADSB4   ,LADSB5   ,LADDR1   ,LADDR2   ,&
            &LADDR3   ,LADDR4   ,LADTP1   ,LADTP2   ,LADPL1   ,&
            &LADPL2   ,LADST1   ,LADST2   ,LADST3   ,LADPB1   ,&
            &LADSC1   ,LADRA1

#ifdef DOC

!  Sous-programme amont : CASTRO
!  --------------------
!  Sous-programmes aval : 
!  --------------------
!  COMMON utilises      : YOMOBS - YOMCOCTP - QACTDO - QACOBS
!  ---------------

!--------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KSELECT
INTEGER_M :: KTYPM
INTEGER_M :: KTYPO

!     DUMMY REAL SCALARS
REAL_B :: PLAT
REAL_B :: PLON



!     LOCAL INTEGER SCALARS
INTEGER_M :: IMES, IZONE

!     LOCAL REAL SCALARS
REAL_B :: ZLON


#include "fcobs.h"

IMES  = 0
IZONE = 0

!--------------------------------------------------------------------

!  - 1 -  Selection en fonction du type de message
!         ----------------------------------------

!  - 1.1 -  Categorie NSYNOP
!           ----------------

IF ( KTYPO == NSYNOP ) THEN

  IF (( (KTYPM == NSRSCD.OR.KTYPM == NATSCD).AND.LADSY1 ).OR.&
   &( (KTYPM == NSHSCD.OR.KTYPM == NABSCD.OR.&
   &KTYPM == NSHRED.OR.KTYPM == NATSHS).AND.LADSY2 ).OR.&
   &( KTYPM == NSYRCD.AND.LADSY3 ) .OR. LADSY4 )&
   &IMES = 1

!  - 1.2 -  Categorie NAIREP
!           ----------------

ELSEIF ( KTYPO == NAIREP ) THEN

  IF ( ( KTYPM == NAIRCD.AND.LADAI1 ) .OR.&
   &( KTYPM == NAMDAR.AND.LADAI2 ) .OR.&
   &( KTYPM == NACARS.AND.LADAI3 )      ) IMES = 1

!  - 1.3 -  Categorie NSATOB
!           ----------------

ELSEIF ( KTYPO == NSATOB ) THEN

  IF ( ( KTYPM == 1.AND.LADSB1 ) .OR.&
   &( KTYPM == 2.AND.LADSB2 ) .OR.&
   &( KTYPM == 3.AND.LADSB3 ) .OR.&
   &( KTYPM == 4.AND.LADSB4 ) .OR.&
   &LADSB5        ) IMES = 1

!  - 1.4 -  Categorie NDRIBU
!           ----------------

ELSEIF ( KTYPO == NDRIBU ) THEN

  IF ( ( KTYPM == NDRBCD.AND.LADDR1 ) .OR.&
   &( KTYPM == NBATHY.AND.LADDR2 ) .OR.&
   &( KTYPM == NTESAC.AND.LADDR3 ) .OR.&
   &( KTYPM == NSST  .AND.LADDR4 )      ) IMES = 1

!  - 1.5 -  Categorie NTEMP
!           ---------------

ELSEIF ( KTYPO == NTEMP ) THEN

  IF ( ( (KTYPM == NLDTCD.OR.KTYPM == NSHTCD.OR.&
   &KTYPM == NTDROP.OR.KTYPM == NMBTMP).AND.LADTP1 )&
   &.OR. (KTYPM == NSIMTE.AND.LADTP2) ) IMES = 1

!  - 1.6 -  Categorie NPILOT
!           ----------------

ELSEIF ( KTYPO == NPILOT ) THEN

  IF ( ( (KTYPM == NLDPCD.OR.KTYPM == NSHPCD).AND.LADPL1 )&
   &.OR. (KTYPM == NWPPCD.AND.LADPL2) ) IMES = 1

!  - 1.7 -  Categorie NSATEM
!           ----------------

ELSEIF ( KTYPO == NSATEM ) THEN

  IF ( ( KTYPM == NSTMCD.AND.LADST1 ) .OR.&
   &( (KTYPM == NGTHR1.OR.KTYPM == NGTHR2).AND.LADST2 ) .OR.&
   &( KTYPM == NGTHRB.AND.LADST3 )      ) IMES = 1

!  - 1.8 -  Categorie NPAOB
!           ---------------

ELSEIF ( KTYPO == NPAOB ) THEN

  IF ( KTYPM == NPABCD.AND.LADPB1 ) IMES = 1

!  - 1.9 -  Categorie NSCATT
!           ----------------

ELSEIF ( KTYPO == NSCATT ) THEN

  IF ( ( KTYPM == NSCAT1.OR. KTYPM == NSCAT2.OR.&
   &KTYPM == NSCAT3 ) .AND. LADSC1 ) IMES = 1

!  - 1.10 -  Categorie NRARAD
!            ----------------

ELSEIF ( KTYPO == NRARAD ) THEN

  IF ( KTYPM == NRARA1.AND.LADRA1 ) IMES = 1

ENDIF

!--------------------------------------------------------------------

!  - 2 -  Selection en fonction de la zone geographique
!         ---------------------------------------------

ZLON = PLON

IF ( ZLON < -180._JPRB ) ZLON = ZLON +&
                            &( ( INT(-180._JPRB-ZLON)/360 ) + 1 ) * 360._JPRB
IF ( ZLON >  180._JPRB ) ZLON = ZLON -&
                            &( ( INT(ZLON-180._JPRB)/360 ) + 1 ) * 360._JPRB

IF ( PLAT <= OBNLAT .AND. PLAT >= OBSLAT .AND.&
     &ZLON >= OBWLON .AND. ZLON <= OBELON       ) IZONE = 1

!--------------------------------------------------------------------

!  - 3 -  Selection definitive
!         --------------------

KSELECT = IMES * IZONE

!--------------------------------------------------------------------
RETURN
END SUBROUTINE CAILLO
