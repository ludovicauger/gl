      SUBROUTINE SUEIOS

!**** *SUEIOS* - ROUTINE TO SET UP FOR USING WORK FILES
!                for ALADIN,called after SUIOS
!     Purpose.   TO SET UP COMMMON BLOCK YEMIOS WHICH CONTAINS   -
!     --------   PARAMETERS FOR USING THE MIO PACKAGE ON LATERAL
!                BOUNDARY WORK FILES. OPENS WORK FILES.

!**   Interface.
!     ----------
!        *CALL* *SUEIOS*

!        Explicit arguments :  None.
!        --------------------

!        Implicit arguments : COMMONS YEMIOS and YEMIOSC
!        --------------------

!     Method.
!     -------

!     Externals.      NONE
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        V. Ducrocq    *CNRM/GMAP* METEO-FRANCE

!     Modifications.
!     --------------
!        Original : 92-07-03
!        95-02-22 : R. Bubnova : some preparation for NH work-file
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGSA    ,NDGEN    ,NDLSUR   ,NFLEVG   ,
     &            NMSMAX
      USE YEMDIM   , ONLY : NG3D3    ,NG2D3    ,LECOBI
      USE YOMCT0   , ONLY : NTASKS   ,LMLTSK
      USE YEMCT0   , ONLY : LEIOLS
      USE YOMIOS   , ONLY : LTRACEIO ,NRECITB  ,NRECITD  ,NBLFOU   ,
     &            NUBLITB  ,NUBLITD  ,NBLIOIFB ,NBLIOIFD ,NRECITB5 ,
     &            NRECITD5 ,NUBLITB5 ,NUBLITD5 ,NBLIOIFB5,NBLIOIFD5,
     &            NRECDTCA ,NRECDTCB ,NUBLDTCA ,NUBLDTCB ,NBLIODFA ,
     &            NBLIODFB ,NBLIOF
      USE YEMIOS   , ONLY : CEIOLS   ,CIOGPNH  ,NEIOLS   ,NEBLIO3  ,
     &            NEIOBF3  ,NPCKFGN  ,NEXPBGN
      USE YOMLUN   , ONLY : NULOUT   ,NULNAM

      IMPLICIT LOGICAL(L)
#include "nemios.h"

!     ------------------------------------------------------------------

!*       1.    PARAMETERS UNDER USER CONTROL.
!              ------------------------------


!*       1.1   SET DEFAULT VALUES


      CEIOLS  = 'meiols '
      CIOGPNH = 'miogpnh'
      NPCKFGN = 1
      NEXPBGN = 6

!*       1.2   READ NAMELIST.

      CALL POSNAM(NULNAM,'NEMIOS')
      READ(NULNAM,NEMIOS)


!     ------------------------------------------------------------------

!*       2.    LATERAL BOUNDARY
!              -----------------

      ILEN=NDLSUR*(NG3D3*NFLEVG+NG2D3)
      NEBLIO3=((ILEN-1)/NBLFOU+1)*NBLFOU
      NEIOBF3=NTASKS

      WRITE(NULOUT,'('' SUEIOS PRINTS '')')
      WRITE(NULOUT,'('' NPCKFGN = '',I2,'' NEXPBGN= '',I2)')
     &                                        NPCKFGN,NEXPBGN
      IF (LEIOLS.AND.LECOBI) THEN
        WRITE(NULOUT,'(''LARGE SCALE WORKFILE IO PARAMETERS'')')
        WRITE(NULOUT,'('' CEIOLS '',A,/
     &   ''NEBLIO3='',I6,'' NEIOFB3='',I6)')
     &   CEIOLS,NEBLIO3,NEIOBF3
      ENDIF

!     ------------------------------------------------------------------


!*       3.  Open files, Inquire informations about buffers and records
!              -------------------------------------------------------

      IF(LMLTSK) THEN
        IUSERS=NTASKS+1
      ELSE
        IUSERS=1
      ENDIF
      IF (LEIOLS.AND.LECOBI) THEN
        IMAXRECS=2*(NDGEN-NDGSA+1)
        CALL MIOOPEN(CEIOLS,NEIOLS,'RAW',IMAXRECS,IUSERS,LTRACEIO,
     &   .TRUE.)
        IREADS=0
        ZDUM=0.
        CALL MIOBUFR(NEIOLS,NEIOBF3,ZDUM,ZDUM,NEBLIO3)
        CALL MIOSREC(NEIOLS,IREADS,0,IMAXRECS,0,0)
      ENDIF
! -------------------------------------------------------------------

!       4. Redefinition of the length of the buffers for ALADIN
!              (for the different fourier workfiles)
!         /description: see YOMIOS /




      NRECITB =(NUBLITB*(NMSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECITD =(NUBLITD*(NMSMAX+1)+(NBLFOU-1))/NBLFOU

      NBLIOIFD=((NUBLITD*(NMSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIOIFB=((NUBLITB*(NMSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU


      NRECDTCA=(NUBLDTCA*(NMSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECDTCB=(NUBLDTCB*(NMSMAX+1)+(NBLFOU-1))/NBLFOU 

      NBLIODFA=((NUBLDTCA*(NMSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIODFB=((NUBLDTCB*(NMSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIOF=MAX(NBLIODFA,NBLIODFB)

      NRECITB5=(NUBLITB5*(NMSMAX+1)+(NBLFOU-1))/NBLFOU
      NRECITD5=(NUBLITD5*(NMSMAX+1)+(NBLFOU-1))/NBLFOU

      NBLIOIFD5=((NUBLITD5*(NMSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU
      NBLIOIFB5=((NUBLITB5*(NMSMAX+1)+NBLFOU-1)/NBLFOU)*NBLFOU

! -------------------------------------------------------------------


      RETURN
      END SUBROUTINE SUEIOS
