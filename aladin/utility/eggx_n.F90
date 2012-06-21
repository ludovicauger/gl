SUBROUTINE EGGX_N(PI,PRA,KROTEQ,PLONR,PLATR,PBETA,PLON1,PLAT1,PLON2,PLAT2,&
                 &PLON0,PLAT0,PRPK,KULOUT,KSOTRP,KGIVO,&
                 &PGELAM,PGELAT,PGM,PGNORX,PGNORY,KDLSA,&
                 &KDLSUR,KDGSA,KDGEN,KDLUN,KDLUX,KDGUN,KDGUX,&
                 &PDELX,PDELY,PLONC,PLATC)

#include "tsmbkind.h"

USE EGGPACK
USE EGGANGLES

#ifdef DOC

!** *EGGX_N*  - the interface to both old and new geographic package of ALADIN

!     Purpose.
!     --------
!      To provide an interface to both new and old geographic setup
!      routines MAKDO and EGGX.
!      Convert between the old EGGX domain definition and the new 
!      domain definition
!      The old definition uses corners, number of grid points and EGGX
!      projection definition parameters
!      The new definition uses the centre of domain, number of grid points
!      and the resolution in x and y.

!**   Interface.
!     ----------
!        *CALL* *EGGX_N

!     Explicit arguments :
!     --------------------

!     INPUT:
!      PRPI : pi (3.14ETC)
!      PRA  : radius of spherical planet
!      KROTEQ : previous rotation parameter
!               here it is a control of the direction of the conversion
!               since the options KROTEQ>0 are already no more supported
!      PLONR : geographic longitude of reference point of rotation
!      PLATR : geographic latitude of reference point of rotation
!      PLON0 : longitude of reference for the projection
!      PLAT0 : latitude of reference for the projection
!      PBETA : angle (in rd) between x-axis and rotated latitude circles
!              at the reference longitude
!              (usually, pbeta = 0. : gives pure projections)
!      KSOTRP : isotropy parameter under projection
!      KGIVO  : choice of reference point for projection
!      KDLSA:KDLSUR : lower and upper first dimensions of arrays (X)
!      KDGSA:KDGEN  : lower and upper second dimensions of arrays (Y)
!      KDLUN:KDLUX  : lower and upper first dimensions of
!                     the domain of interest, where arrays are initialized.
!      KDGUN:KDGUX  : lower and upper second dimensions of
!                     the domain of interest, where arrays are initialized.
!      KULOUT : unit of control prints file

!     INPUT/OUTPUT (depending on KROTEQ):
!      PLON1, PLAT1 : latitude of the south-west corner of useful domain
!      PLON2, PLAT2 : latitude of the north-east corner of useful domain
!      PLONC, PLATC : longitude and latitude of the centre of domain
!      PDELX, PDELY : horizontal resolution in x and y direction
!      PRPK  : projection parameter and definition in the old EGGX
!              PRPK = 10. projection type self determined
!                         by minimizing the variation of the map factor
!              PRPK = 1.  polar stereographic projection
!              0. < PRPK < 1.  lambert conformal projection with
!                              cone parameter prpk
!              PRPK = 0.  mercator conformal projection
!              PRPK < 0.  no projection
!             on output, PRPK contains the effective projection
!             parameter that has been used

!     OUTPUT:
!      PGELAM, PGELAT : longitude and latitude of the grid points
!      PGM            : map factor at the grid points
!      PGNORX, PGNORY : components of the vector pointing to the north pole
!                       at the grid points locations

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!      The parameter KROTEQ controls the direction in which the conversion
!      is performed:
!        KROTEQ<0: the new parameter set defining the domain and projection
!                  (PLON0,PLAT0,PLONC,PLATC,PDELX,PDELY) is converted
!                  to the old one by the call of MAKDO
!        KROTEQ=0: the old parameter set defining the domain and projection
!                  (PLONR,PLATR,PBETA,PLON1,PLAT1,PLON2,PLAT2,PLON0,PLAT0,
!                  PRPK,KSOTRP,KGIVO) is converted to the new one by the
!                  call of EGGX
!      All geographic coordinates must be in radians.
!      All latitudes in <-PI/2;PI/2>, all longitudes <-PI;+PI>.
!********* future : All latitudes in <-PI/2;PI/2>, all longitudes <0;2*PI>

!     Externals.
!     ----------
!      EGGX : old geographic setup routine
!      MAKDO: new geographic setup routine

!     Reference.
!     ----------

!     Author.
!     -------
!       Jean-Daniel GRIL, 2000-2001

!     Modifications.
!     --------------
!       Modified in April 2001 by M.Janousek:
!           all input/output angles are in radians
!           add check of unsupported old EGGX domains
!        C. Fischer & J.D. Gril 02-04-16 : Improve new EGGX calls
!     ------------------------------------------------------------------

#endif

IMPLICIT NONE

REAL_B, INTENT(in)        :: PI, PRA
INTEGER_M, INTENT(inout)  :: KDLUN, KDLUX, KDGUN, KDGUX,&
                            &KDLSA, KDLSUR, KDGSA, KDGEN,&
                            &KROTEQ, KSOTRP, KGIVO
INTEGER_M, INTENT(in)     :: KULOUT
REAL_B, INTENT(inout)     :: PLON0, PLAT0, PLONC, PLATC,&
                            &PDELX, PDELY,&
                            &PLONR, PLATR, PBETA,&
                            &PLON1, PLAT1, PLON2, PLAT2,&
                            &PRPK
REAL_B, DIMENSION(KDLSA:KDLSUR,KDGSA:KDGEN), INTENT(out) :: PGELAM,PGELAT,&
                                                           &PGM,PGNORX,PGNORY 

TYPE (LOLA)                           :: TLKRES, TLCENT, TLSW_LOLA, TLNE_LOLA
TYPE (XY)                             :: TLSW_XY , TLNE_XY, TLCENT_XY
TYPE (LOLA), DIMENSION(KDLUX-KDLUN+1,KDGUX-KDGUN+1)  :: TLGRID_LOLA
TYPE (NBPTS)                                         :: TLNB_PTS
TYPE (PGN), DIMENSION(KDLUX-KDLUN+1,KDGUX-KDGUN+1)   :: TLGRID_PGN
TYPE (DELTA)                                         :: TLDEL
TYPE (ERROR)                                         :: TLERR
TYPE (DOMI)                                          :: TLGRID_INFO
REAL_B, DIMENSION(KDLUX-KDLUN+1,KDGUX-KDGUN+1)       :: ZGRID_MF 
REAL_B                                               :: ZRTD, ZPI, ZRA
TYPE (PARAM_PROJ)                                    :: TLMODDOM


! The routine can be sometimes called before constants are initialized
! Check if it is the case and then set defaults
IF (INT(PI*100._JPRB) == 314) THEN
  ZPI=PI
  ZRA=PRA
ELSE
  ZPI=ASIN(_ONE_)*_TWO_
  ZRA=6371229._JPRB
ENDIF

ZRTD = 180.0_JPRB/ZPI
PGELAM = _ZERO_
PGELAT = _ZERO_
PGM    = _ZERO_
PGNORX = _ZERO_
PGNORY = _ZERO_

WRITE(KULOUT,*) '********* INFO of Input data in EGGX_N **************'
WRITE(KULOUT,*) 'PLON0 (rd) = ',PLON0,'PLON0 (dg) = ',PLON0*ZRTD
WRITE(KULOUT,*) 'PLAT0 (rd) = ',PLAT0,'PLAT0 (dg) = ',PLAT0*ZRTD 
WRITE(KULOUT,*) 'PLONC (rd) = ',PLONC,'PLONC (dg) = ',PLONC*ZRTD
WRITE(KULOUT,*) 'PLATC (rd) = ',PLATC,'PLATC (dg) = ',PLATC*ZRTD 
WRITE(KULOUT,*) 'PLON1 (rd) = ',PLON1,'PLON1 (dg) = ',PLON1*ZRTD
WRITE(KULOUT,*) 'PLAT1 (rd) = ',PLAT1,'PLAT1 (dg) = ',PLAT1*ZRTD
WRITE(KULOUT,*) 'PLON2 (rd) = ',PLON2,'PLON2 (dg) = ',PLON2*ZRTD
WRITE(KULOUT,*) 'PLAT2 (rd) = ',PLAT2,'PLAT2 (dg) = ',PLAT2*ZRTD 
WRITE(KULOUT,*) 'PDELX      = ',PDELX
WRITE(KULOUT,*) 'PDELY      = ',PDELY
WRITE(KULOUT,*) 'KROTEQ     = ',KROTEQ
WRITE(KULOUT,*) '****************************************************'

IF (KROTEQ < 0) THEN

   WRITE(KULOUT,*) 'KROTEQ < 0 : New Eggx domain'

  ! the input parameters are in the new style of the domain definition

   KROTEQ           = -1
   KSOTRP           = 0
   KGIVO            = 0
   PLONR            = _ZERO_
   PLATR            = _ZERO_
   PBETA            = _ZERO_
   TLKRES%LON       = PLON0*ZRTD
   TLKRES%LAT       = PLAT0*ZRTD
   TLCENT%LON       = PLONC*ZRTD
   TLCENT%LAT       = PLATC*ZRTD
   TLKRES      = ANGLE_DOMAIN(TLKRES,ZPI,'-+','D')
   TLCENT      = ANGLE_DOMAIN(TLCENT,ZPI,'-+','D')
   TLDEL%ONX        = PDELX
   TLDEL%ONY        = PDELY
   TLNB_PTS%ONX     = KDLUX-KDLUN+1
   TLNB_PTS%ONY     = KDGUX-KDGUN+1

   CALL MAKDO(TLKRES,TLCENT,TLDEL,TLNB_PTS,TLGRID_LOLA,&
             &ZGRID_MF,TLGRID_PGN,TLGRID_INFO,TLERR,.TRUE.,.TRUE.,&
             &ZPI,ZRA,KULOUT)

   PLON1                           = TLGRID_LOLA(1,1)%LON
   PLAT1                           = TLGRID_LOLA(1,1)%LAT
   PLON2                           = TLGRID_LOLA(TLNB_PTS%ONX,TLNB_PTS%ONY)%LON
   PLAT2                           = TLGRID_LOLA(TLNB_PTS%ONX,TLNB_PTS%ONY)%LAT
   PLON0                           = TLKRES%LON
   PLAT0                           = TLKRES%LAT 
   PLONC                           = TLCENT%LON
   PLATC                           = TLCENT%LAT
   PRPK                            = TLGRID_INFO%INFO_PROJ%KL
   PGELAM(KDLUN:KDLUX,KDGUN:KDGUX) =&
                         & TLGRID_LOLA(1:TLNB_PTS%ONX,1:TLNB_PTS%ONY)%LON
   PGELAT(KDLUN:KDLUX,KDGUN:KDGUX) =&
                         & TLGRID_LOLA(1:TLNB_PTS%ONX,1:TLNB_PTS%ONY)%LAT
   PGM(KDLUN:KDLUX,KDGUN:KDGUX)    = ZGRID_MF(1:TLNB_PTS%ONX,1:TLNB_PTS%ONY)
   PGNORX(KDLUN:KDLUX,KDGUN:KDGUX) =&
                         & TLGRID_PGN(1:TLNB_PTS%ONX,1:TLNB_PTS%ONY)%ONX
   PGNORY(KDLUN:KDLUX,KDGUN:KDGUX) =&
                         & TLGRID_PGN(1:TLNB_PTS%ONX,1:TLNB_PTS%ONY)%ONY

ELSE

   ! KROTEQ>0 => the input is in the old style

   ! Some old EGGX domains are no more supported in ALADIN
   ! Check if that is not the case of this domain
   IF (KROTEQ > 0) THEN
     WRITE(KULOUT,*) 'EGGX_N: NROTEQ=',KROTEQ,&
                    &' IS NOT VALID VALUE, IT MUST BE ZERO!'
     CALL ABOR1('EGGX_N: UNSUPPORTED NROTEQ')
   ELSEIF (PBETA /= _ZERO_ .AND. PRPK == _ZERO_) THEN
     WRITE(KULOUT,*) 'EGGX_N: ROTATED DOMAIN IN MERCATOR PROJECTION NOT&
                     &SUPPORTED (EBETA HAS TO BE 0)'
     CALL ABOR1('EGGX_N: UNSUPPORTED EBETA')
   ELSEIF ( ABS(PRPK-ABS(SIN(PLAT0))) > 1.E-7 ) THEN
     WRITE(KULOUT,*) 'EGGX_N: YOU SEEM TO HAVE A SECANT CASE OF PROJECTION'
     WRITE(KULOUT,*) '       ERPK=',PRPK,'  SIN(ELAT0)=',SIN(PLAT0)
     CALL ABOR1('EGGX_N: UNSUPPORTED SECANT PROJECTION')
   ENDIF

   WRITE(KULOUT,*) 'KROTEQ = 0 : Old Eggx domain'

   ! Call EGGX to handle cases when corners may change

   IF(KSOTRP /= 0 .OR. KGIVO/=0 .OR. PRPK==10._JPRB) THEN

     WRITE(KULOUT,*) 'Call EGGX to handle cases when corners may change'
     WRITE(KULOUT,*) 'KSOTRP = ',KSOTRP,'  KGIVO = ',KGIVO,'  PRPK = ',PRPK

     CALL EGGX(ZPI,ZRA,KROTEQ,PLONR,PLATR,PBETA,PLON1,PLAT1,PLON2,PLAT2,&
              &PLON0,PLAT0,PRPK,KULOUT,KSOTRP,KGIVO,&
              &PGELAM,PGELAT,PGM,PGNORX,PGNORY,KDLSA,KDLSUR,KDGSA,KDGEN,&
              &KDLUN,KDLUX,KDGUN,KDGUX,PDELX,PDELY)
   ENDIF

   ! Now calculate x,y coordinates of the corners, compute the centre
   ! point and convert it to lat-lon by the EGGPACK functions

   TLKRES%LON=PLON0*ZRTD
   TLKRES%LAT=PLAT0*ZRTD
   TLKRES=ANGLE_DOMAIN(TLKRES,ZPI,'-+','D')
   TLMODDOM=REF_DATAS(TLKRES,ZPI,ZRA)
   
   TLSW_LOLA%LON=PLON1
   TLSW_LOLA%LAT=PLAT1
   TLNE_LOLA%LON=PLON2
   TLNE_LOLA%LAT=PLAT2
   TLSW_LOLA=ANGLE_DOMAIN(TLSW_LOLA,ZPI,'-+','R')
   TLNE_LOLA=ANGLE_DOMAIN(TLNE_LOLA,ZPI,'-+','R')
   TLSW_XY=LATLON_TO_XY(TLSW_LOLA,TLMODDOM,ZPI)
   TLNE_XY=LATLON_TO_XY(TLNE_LOLA,TLMODDOM,ZPI)
   TLCENT_XY%X=(TLSW_XY%X+TLNE_XY%X)*_HALF_
   TLCENT_XY%Y=(TLSW_XY%Y+TLNE_XY%Y)*_HALF_
   TLCENT=ANGLE_DOMAIN(XY_TO_LATLON(TLCENT_XY,TLMODDOM,ZPI),ZPI,'0+','R')
   PLONC=TLCENT%LON
   PLATC=TLCENT%LAT
   PDELX=ABS(TLNE_XY%X-TLSW_XY%X)/REAL(KDLUX-KDLUN,JPRB)
   PDELY=ABS(TLNE_XY%Y-TLSW_XY%Y)/REAL(KDGUX-KDGUN,JPRB)

   WRITE(KULOUT,*) 'SWX = ',TLSW_XY%X,'NEX = ',TLNE_XY%X,'CEX = ',TLCENT_XY%X
   WRITE(KULOUT,*) 'SWY = ',TLSW_XY%Y,'NEY = ',TLNE_XY%Y,'CEY = ',TLCENT_XY%Y
   
END IF

WRITE(KULOUT,*) '********* INFO before Return out of EGGX_N *********'
WRITE(KULOUT,*) 'PLON0 (rd) = ',PLON0,'PLON0 (dg) = ',PLON0*ZRTD
WRITE(KULOUT,*) 'PLAT0 (rd) = ',PLAT0,'PLAT0 (dg) = ',PLAT0*ZRTD 
WRITE(KULOUT,*) 'PLONC (rd) = ',PLONC,'PLONC (dg) = ',PLONC*ZRTD
WRITE(KULOUT,*) 'PLATC (rd) = ',PLATC,'PLATC (dg) = ',PLATC*ZRTD 
WRITE(KULOUT,*) 'PLON1 (rd) = ',PLON1,'PLON1 (dg) = ',PLON1*ZRTD
WRITE(KULOUT,*) 'PLAT1 (rd) = ',PLAT1,'PLAT1 (dg) = ',PLAT1*ZRTD
WRITE(KULOUT,*) 'PGELAM(KDLUN,KDGUN):SW (rd) = ',PGELAM(KDLUN,KDGUN)
WRITE(KULOUT,*) 'PGELAM(KDLUN,KDGUN):SW (dg) = ',PGELAM(KDLUN,KDGUN)*ZRTD
WRITE(KULOUT,*) 'PGELAT(KDLUN,KDGUN):SW (rd) = ',PGELAT(KDLUN,KDGUN)
WRITE(KULOUT,*) 'PGELAT(KDLUN,KDGUN):SW (dg) = ',PGELAT(KDLUN,KDGUN)*ZRTD
WRITE(KULOUT,*) 'PLON2 (rd) = ',PLON2,'PLON2 (dg) = ',PLON2*ZRTD
WRITE(KULOUT,*) 'PLAT2 (rd) = ',PLAT2,'PLAT2 (dg) = ',PLAT2*ZRTD
WRITE(KULOUT,*) 'PGELAM(KDLUX,KDGUX):NE (rd) = ',PGELAM(KDLUX,KDGUX)
WRITE(KULOUT,*) 'PGELAM(KDLUX,KDGUX):NE (dg) = ',PGELAM(KDLUX,KDGUX)*ZRTD
WRITE(KULOUT,*) 'PGELAT(KDLUX,KDGUX):NE (rd) = ',PGELAT(KDLUX,KDGUX)
WRITE(KULOUT,*) 'PGELAT(KDLUX,KDGUX):NE (dg) = ',PGELAT(KDLUX,KDGUX)*ZRTD
WRITE(KULOUT,*) 'PRPK = ',PRPK
WRITE(KULOUT,*) 'PGM(KDLUN,KDGUN)    (SW) = ',PGM(KDLUN,KDGUN)
WRITE(KULOUT,*) 'PGNORX(KDLUN,KDGUN) (SW) = ',PGNORX(KDLUN,KDGUN)
WRITE(KULOUT,*) 'PGNORY(KDLUN,KDGUN) (SW) = ',PGNORY(KDLUN,KDGUN)
WRITE(KULOUT,*) 'PDELX = ',PDELX
WRITE(KULOUT,*) 'PDELY = ',PDELY
WRITE(KULOUT,*) '****************************************************'

RETURN
END SUBROUTINE EGGX_N
