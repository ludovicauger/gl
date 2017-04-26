SUBROUTINE FIELDS_WRITE(FLD) 

USE PARKIND1 , ONLY : JPIM, JPRB
USE IOSTREAM_MIX , ONLY : SETUP_IOSTREAM, SETUP_IOREQUEST, INQUIRE_GRIB,&
 & IO_PUT, CLOSE_IOSTREAM, TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST
USE FIELDS_MOD,    ONLY : FIELDS
USE YOMGRIB,  ONLY : NLOCGRB
USE YOMLUN,   ONLY : NULOUT
USE YOM_YGFL, ONLY : YGFL
USE YOMCT0   , ONLY : NFPOS

IMPLICIT NONE

TYPE(FIELDS),    INTENT(INOUT) :: FLD
INTEGER(KIND=JPIM) :: NUM

TYPE(TYPE_IOSTREAM) :: YL_IOSTREAM
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST
INTEGER(KIND=JPIM) :: IOPROC,ILEVS(FLD%GEOM%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: ILEVS2D(1)
INTEGER(KIND=JPIM) :: JL,IGRIB2D(FLD%GEOM%YRDIMV%NFLEVG)
INTEGER(KIND=JPIM) :: JKGLO,ICEND,IBL

character(len=13) :: oops_u_filename
character(len=13) :: oops_v_filename
character(len=13) :: oops_t_filename
character(len=17) :: oops_q_filename
character(len=17) :: oops_surfp_filename

#include "su_grib_api.intfb.h"
#include "surip0.intfb.h"

NUM=1
!! check we have a proper integer!
write(0,*) 'FIELDS_WRITE : ',NUM

NLOCGRB=1 !This is not good
CALL SURIP0(NULOUT)   ! Set up date and time
!NFPOS=2
CALL SU_GRIB_API(FLD%GEOM)

IOPROC=1


!TEMP

IGRIB2D=130

DO JL=1,FLD%GEOM%YRDIMV%NFLEVG
  ILEVS(JL)=JL
ENDDO

!! filename rubbish!
if (NUM==0) then
  oops_u_filename = 'oops_file_U_0'
  oops_v_filename = 'oops_file_V_0'
  oops_t_filename = 'oops_file_T_0'
  oops_q_filename = 'oops_file_humid_0'
  oops_surfp_filename = 'oops_file_surfp_0'
elseif (NUM==1) then
  oops_u_filename = 'oops_file_U_1'
  oops_v_filename = 'oops_file_V_1'
  oops_t_filename = 'oops_file_T_1'
  oops_q_filename = 'oops_file_humid_1'
  oops_surfp_filename = 'oops_file_surfp_1'
elseif (NUM==2) then
  oops_u_filename = 'oops_file_U_2'
  oops_v_filename = 'oops_file_V_2'
  oops_t_filename = 'oops_file_T_2'
  oops_q_filename = 'oops_file_humid_2'
  oops_surfp_filename = 'oops_file_surfp_2'
elseif (NUM==3) then
  oops_u_filename = 'oops_file_U_3'
  oops_v_filename = 'oops_file_V_3'
  oops_t_filename = 'oops_file_T_3'
  oops_q_filename = 'oops_file_humid_3'
  oops_surfp_filename = 'oops_file_surfp_3'
elseif (NUM==4) then
  oops_u_filename = 'oops_file_U_4'
  oops_v_filename = 'oops_file_V_4'
  oops_t_filename = 'oops_file_T_4'
  oops_q_filename = 'oops_file_humid_4'
  oops_surfp_filename = 'oops_file_surfp_4'
elseif (NUM==5) then
  oops_u_filename = 'oops_file_U_5'
  oops_v_filename = 'oops_file_V_5'
  oops_t_filename = 'oops_file_T_5'
  oops_q_filename = 'oops_file_humid_5'
  oops_surfp_filename = 'oops_file_surfp_5'
elseif (NUM==6) then
  oops_u_filename = 'oops_file_U_6'
  oops_v_filename = 'oops_file_V_6'
  oops_t_filename = 'oops_file_T_6'
  oops_q_filename = 'oops_file_humid_6'
  oops_surfp_filename = 'oops_file_surfp_6'
elseif (NUM==7) then
  oops_u_filename = 'oops_file_U_7'
  oops_v_filename = 'oops_file_V_7'
  oops_t_filename = 'oops_file_T_7'
  oops_q_filename = 'oops_file_humid_7'
  oops_surfp_filename = 'oops_file_surfp_7'
end if


!! U field
CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',oops_u_filename,'W',KIOMASTER=IOPROC,LDNOHELP=.TRUE.)

CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KRESOL=FLD%GEOM%YRDIM%NRESOL,&
                     & KPROMA=FLD%GEOM%YRDIM%NPROMA,KGRIB2D=IGRIB2D,KLEVS2D=ILEVS,CDLEVTYPE='ML')

CALL IO_PUT(FLD%GEOM%YRDIM,YL_IOSTREAM,YL_IOREQUEST,PR3=FLD%YRGMV%GMV(:,:,FLD%YRGMV%YT0%MU,:))

CALL CLOSE_IOREQUEST(YL_IOREQUEST)

CALL CLOSE_IOSTREAM(YL_IOSTREAM)
!! V field
CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',oops_v_filename,'W',KIOMASTER=IOPROC,LDNOHELP=.TRUE.)

CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KRESOL=FLD%GEOM%YRDIM%NRESOL,&
                     & KPROMA=FLD%GEOM%YRDIM%NPROMA,KGRIB2D=IGRIB2D,KLEVS2D=ILEVS,CDLEVTYPE='ML')

CALL IO_PUT(FLD%GEOM%YRDIM,YL_IOSTREAM,YL_IOREQUEST,PR3=FLD%YRGMV%GMV(:,:,FLD%YRGMV%YT0%MV,:))

CALL CLOSE_IOREQUEST(YL_IOREQUEST)

CALL CLOSE_IOSTREAM(YL_IOSTREAM)


!! T field
CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',oops_t_filename,'W',KIOMASTER=IOPROC,LDNOHELP=.TRUE.)

CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KRESOL=FLD%GEOM%YRDIM%NRESOL,&
                     & KPROMA=FLD%GEOM%YRDIM%NPROMA,KGRIB2D=IGRIB2D,KLEVS2D=ILEVS,CDLEVTYPE='ML')

CALL IO_PUT(FLD%GEOM%YRDIM,YL_IOSTREAM,YL_IOREQUEST,PR3=FLD%YRGMV%GMV(:,:,FLD%YRGMV%YT0%MT,:))

CALL CLOSE_IOREQUEST(YL_IOREQUEST)

CALL CLOSE_IOSTREAM(YL_IOSTREAM)

!HUMIDITY

IGRIB2D=133

DO JL=1,FLD%GEOM%YRDIMV%NFLEVG
  ILEVS(JL)=JL
ENDDO

CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',oops_q_filename,'W',KIOMASTER=IOPROC,LDNOHELP=.TRUE.)

CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KRESOL=FLD%GEOM%YRDIM%NRESOL,&
                     & KPROMA=FLD%GEOM%YRDIM%NPROMA,KGRIB2D=IGRIB2D,KLEVS2D=ILEVS,CDLEVTYPE='ML')

CALL IO_PUT(FLD%GEOM%YRDIM,YL_IOSTREAM,YL_IOREQUEST,PR3=FLD%YRGFL%GFL(:,:,YGFL%YQ%MP,:))

CALL CLOSE_IOREQUEST(YL_IOREQUEST)

CALL CLOSE_IOSTREAM(YL_IOSTREAM)

!SURFACE PRESSURE

IGRIB2D=134

DO JL=1,FLD%GEOM%YRDIMV%NFLEVG
  ILEVS(JL)=JL
ENDDO

CALL SETUP_IOSTREAM(YL_IOSTREAM,'CIO',oops_surfp_filename,'W',KIOMASTER=IOPROC,LDNOHELP=.TRUE.)

CALL SETUP_IOREQUEST(YL_IOREQUEST,'GRIDPOINT_FIELDS',LDGRIB=.TRUE.,KRESOL=FLD%GEOM%YRDIM%NRESOL,&
                     & KPROMA=FLD%GEOM%YRDIM%NPROMA,KGRIB2D=IGRIB2D(1:1),KLEVS2D=ILEVS(1:1),CDLEVTYPE='ML')

CALL IO_PUT(FLD%GEOM%YRDIM,YL_IOSTREAM,YL_IOREQUEST,PR3=FLD%YRGMV%GMVS(:,FLD%YRGMV%YT0%MSP:FLD%YRGMV%YT0%MSP,:))

CALL CLOSE_IOREQUEST(YL_IOREQUEST)

CALL CLOSE_IOSTREAM(YL_IOSTREAM)



END SUBROUTINE FIELDS_WRITE



