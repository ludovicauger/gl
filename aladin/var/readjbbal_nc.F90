SUBROUTINE READJBBAL_NC(YDGEOMETRY,CDFILE,KSMAX,KMSMAX,KFLEVG,PBFACT,PSDIV,PSTPS,PSHUM)

!**** *READJBBAL_NC* - Read coefficients from stabal.bal file, NETCF version

!     Purpose. Prepare the error covariance model.
!     --------

!     Interface. CALL READJBBAL_NC
!     ----------

!     Explicit arguments : 
!     -------------------- 
!        CDFILE        : name of the stabal balance file, in general stabal96_bal.nc
!        KSMAX,KMSMAX : truncations
!        KFLEV         : vertical dimension
!        PFACT         : 
!        PSDIV         :
!        PSTPS         :
!        PSHUM         :

!     Implicit arguments : 
!     --------------------

!     Method.   
!     -------
!               From readjbbal

!     Externals: NETCDF
!     ----------

!     Author : Yann Michel, CNRM/GMAP
!     --------
!      25th Aug. 2017

!     Modifications :
!     ---------------
!     ------------------------------------------------------------------
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   ,ONLY : NULOUT
USE YOMMP0   ,ONLY : NPROC    ,MYPROC
USE NETCDF
!     ------------------------------------------------------------------
IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
CHARACTER(LEN=*) , INTENT(IN)  :: CDFILE
INTEGER(KIND=JPIM), INTENT(INOUT):: KSMAX
INTEGER(KIND=JPIM), INTENT(INOUT):: KMSMAX
INTEGER(KIND=JPIM), INTENT(INOUT):: KFLEVG
REAL(KIND=JPRB) ,ALLOCATABLE , INTENT(OUT) :: PBFACT(:) 
REAL(KIND=JPRB) ,ALLOCATABLE , INTENT(OUT) :: PSDIV(:,:,:) 
REAL(KIND=JPRB) ,ALLOCATABLE , INTENT(OUT) :: PSTPS(:,:,:) 
REAL(KIND=JPRB) ,ALLOCATABLE , INTENT(OUT) :: PSHUM(:,:,:) 
!     ------------------------------------------------------------------
!        GSA file-specific data
CHARACTER :: CLID*10
CHARACTER :: CLCOM*70

INTEGER(KIND=JPIM) :: IORIG, IDGL, IDGUX
INTEGER(KIND=JPIM) :: IDLON, IDLUX, KFLEVGP1, ISMAX, ISPEC2
INTEGER(KIND=JPIM) :: NCID
INTEGER(KIND=JPIM) :: NFLEV_ID, KSPEC2G_ID
INTEGER(KIND=JPIM) :: FACT1_ID, SDIV_PB_ID,STPS_PB_ID,STPS_DIVU_ID
INTEGER(KIND=JPIM) :: SQ_PB_ID, SQ_DIVU_ID, SQ_TPSU_ID

INTEGER(KIND=JPIM), PARAMETER :: IOMASTER = 1
 
REAL(KIND=JPRB) :: ZLAT0, ZLAT1, ZLAT2, ZLON0, ZLON1, ZLON2
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "abor1.intfb.h"
#include "edog.intfb.h"
#include "ecommjbbal.intfb.h"
#include "ncerr.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READJBBAL_NC',0,ZHOOK_HANDLE)
!     -----------------------------------------------------------------

!  1. Setup of the statistical balance operator (J.Derber, L.Berre)
!     -----------------------------------------------------------------
WRITE(NULOUT,*) 'READJBBAL_NC:: Read data for statistical balance operator'

!   1.1 Open STABAL file
CALL NCERR(NF90_OPEN(TRIM(CDFILE),NF90_NOWRITE,NCID))

!  GSA file header
CALL NCERR(nf90_get_att(NCID,nf90_global,'ID',CLID))
WRITE(NULOUT,*) 'GSA ID=',CLID
IF(CLID/='ALADIN98') CALL ABOR1('Bad ID in GSA file')
CALL NCERR(nf90_get_att(NCID,nf90_global,'COMMENT',CLCOM))
WRITE(NULOUT,*) ' Description : ',CLCOM
!* check netcdf to see how date is encoded ? (not done)
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'WMO_CENTRE',IORIG))
WRITE(NULOUT,*) ' Center=',IORIG

!       Read GSA set 1 : model geometry
!       --------------------------------------------------

!* geometry : reals (coordinates)
!       --------------------------------------------------
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELON1',ZLON1))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELON2',ZLON2))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELON0',ZLON0))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELAT1',ZLAT1))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELAT2',ZLAT2))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'ELAT0',ZLAT0))
!* geometry : integers (grid dimensions)
!       --------------------------------------------------
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NDGL',IDGL))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NDLON',IDLON))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NDGUX',IDGUX))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NDLUX',IDLUX))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NSMAX',ISMAX))
CALL NCERR(NF90_GET_ATT(NCID,NF90_GLOBAL,'NMSMAX',KMSMAX))

!       Get dimensions : ID then size
!       --------------------------------------------------
CALL NCERR(NF90_INQ_DIMID(NCID,'NFLEV',NFLEV_ID))
CALL NCERR(NF90_INQUIRE_DIMENSION(NCID,NFLEV_ID,LEN=KFLEVG))
CALL NCERR(NF90_INQ_DIMID(NCID,'KSPEC2G',KSPEC2G_ID))
CALL NCERR(NF90_INQUIRE_DIMENSION(NCID,KSPEC2G_ID,LEN=ISPEC2))

!  check model geometry description
!  (LELAM case, adapted for some files only, check your festat prog. !)
!! optional last argument set to false so that we won't abort if stabal
!! truncature ~= guess truncature
CALL EDOG(YDGEOMETRY,ZLON0,ZLAT0,ZLON1,ZLAT1,ZLON2,ZLAT2,&
     & IDGL,IDLON,IDGUX,IDLUX,KSMAX,KMSMAX,KFLEVG,.FALSE.)
WRITE(NULOUT,*) 'FILE GEOMETRY : NSMAX=',KSMAX,' NFLEV=',KFLEVG,' NSPECG2=',ISPEC2
KFLEVGP1=KFLEVG+1

!       Allocate
!       --------------------------------------------------
ALLOCATE(PSDIV(KFLEVG,KFLEVG,0:KSMAX))
ALLOCATE(PSTPS(KFLEVG+1,2*KFLEVG,0:KSMAX))
ALLOCATE(PSHUM(KFLEVG,3*KFLEVG+1,0:KSMAX))
ALLOCATE(PBFACT(ISPEC2))

WRITE(NULOUT,9990) 'PBFACT  ',SIZE(PBFACT),SHAPE(PBFACT)
WRITE(NULOUT,9990) 'PSDIV   ',SIZE(PSDIV),SHAPE(PSDIV)
WRITE(NULOUT,9990) 'PSTPS   ',SIZE(PSTPS),SHAPE(PSTPS)
WRITE(NULOUT,9990) 'PSHUM   ',SIZE(PSHUM),SHAPE(PSHUM)
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

IF (MYPROC==IOMASTER) THEN
   CALL GSTATS(1706,0)

   !  GSA set 2 : fact coefficients
   WRITE(NULOUT,*) ' reading GSA set 2 : fact coefficients'
   CALL NCERR(NF90_INQ_VARID(NCID,'FACT1',FACT1_ID))
   CALL NCERR(NF90_GET_VAR(NCID,FACT1_ID,PBFACT))

   !  GSA set 3 : SDIV matrices
   WRITE(NULOUT,*) ' reading GSA set 3 : SDIV matrices'
   CALL NCERR(NF90_INQ_VARID(NCID,'SDIV_PB',SDIV_PB_ID))
   CALL NCERR(NF90_GET_VAR(NCID,SDIV_PB_ID,PSDIV(1:KFLEVG,1:KFLEVG,0:ISMAX)))
   
   !  GSA set 4 : STPS/Pb matrices
   WRITE(NULOUT,*) ' reading GSA set 4 : STPS/Pb matrices'
   CALL NCERR(NF90_INQ_VARID(NCID,'STPS_PB',STPS_PB_ID))
   CALL NCERR(NF90_GET_VAR(NCID,STPS_PB_ID,PSTPS(1:KFLEVGP1,1:KFLEVG,0:ISMAX)))

   !  GSA set 5 : STPS/divu matrices
   WRITE(NULOUT,*) ' reading GSA set 5 : STPS/divu matrices'
   CALL NCERR(NF90_INQ_VARID(NCID,'STPS_DIVU',STPS_DIVU_ID))
   CALL NCERR(NF90_GET_VAR(NCID,STPS_DIVU_ID,PSTPS(1:KFLEVGP1,KFLEVGP1:(2*KFLEVG),0:ISMAX)))
  
   !  GSA set 6 : SHUM/Pb matrices
   WRITE(NULOUT,*) ' reading GSA set 6 : SHUM/Pb matrices'
   CALL NCERR(NF90_INQ_VARID(NCID,'SQ_PB',SQ_PB_ID))
   CALL NCERR(NF90_GET_VAR(NCID,SQ_PB_ID,PSHUM(1:KFLEVG,1:KFLEVG,0:ISMAX)))
   
   !  GSA set 7 : SHUM/divu matrices
   WRITE(NULOUT,*) ' reading GSA set 7 : SHUM/divu matrices'
   CALL NCERR(NF90_INQ_VARID(NCID,'SQ_DIVU',SQ_DIVU_ID))
   CALL NCERR(NF90_GET_VAR(NCID,SQ_DIVU_ID,PSHUM(1:KFLEVG,KFLEVGP1:(2*KFLEVG),0:ISMAX)))

   !  GSA set 8 : SHUM/Tpsu matrices
   WRITE(NULOUT,*) ' reading GSA set 8 : SHUM/Tpsu matrices'
   CALL NCERR(NF90_INQ_VARID(NCID,'SQ_TPSU',SQ_TPSU_ID))
   CALL NCERR(NF90_GET_VAR(NCID,SQ_TPSU_ID,PSHUM(1:KFLEVG,(2*KFLEVG+1):(3*KFLEVG+1),0:ISMAX)))
  
   CALL GSTATS(1706,1)
ENDIF

!       Close
!       --------------------------------------------------
CALL NCERR(NF90_CLOSE(NCID))

!  2. Distribute to other processors
!     -----------------------------------------------------------------
IF (NPROC>1) THEN
   CALL ECOMMJBBAL(KFLEVG,KSMAX,ISPEC2,PBFACT,PSDIV,PSTPS,PSHUM)
ENDIF
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('READJBBAL_NC',1,ZHOOK_HANDLE)
!     ------------------------------------------------------------------
END SUBROUTINE READJBBAL_NC

