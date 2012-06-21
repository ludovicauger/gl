SUBROUTINE HPOSLAG(KFLDFPB,KDYN,KPHY,KAFPB1,CDCONF,PFPBUF1)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG   ,NDGUN    ,NDGUX    ,&
            &NDGSAFPH ,NDGENFPH
USE YOMMP    , ONLY : NFPOFF

#ifdef DOC

!**** *HPOSLAG*  - FULL-POS: 
!                  HORIZONTAL INTERPOLATION AT PP. POINTS - LAGGED PART

!                  Calculations are DM-local if distributed memory.

!     PURPOSE.
!     --------
!        MANAGEMENT OF THE HORIZONTAL INTERPOLATIONS AND THE PBL DISPLACEMENT

!**   INTERFACE.
!     ----------
!       *CALL* *HPOSLAG*

!        EXPLICIT ARGUMENTS
!        --------------------
!          Variables KFPB1,KFLDFPB,KDYN,KPHY,CDCONF are DM-global.
!          Variables KGL1,KGL2,KAFPB1,PFPBUF1 are DM-local.

!          All dummy arguments are input variables.

!          KFLDFPB: number of fields in the output post-processing buffer
!          KDYN   : number of input dynamic fields
!          KPHY   : number of input physical fields
!          KAFPB1 : horizontal dimension of a field in the buffer
!          CDCONF : configuration of work
!          PFPBUF1: interpolation buffer containing the fields to interpolate  

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPOSHOR.
!      Is called by SCAN2MDM.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified FEB 1997 by K. YESSAD:
!          - PFPBUF1 dimensioned with KAFPB1, remove KPROMH.
!          - parallelisation of FULL-POS.
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.
!        R. El Khatib 98-10-08 Remove useless KSTGLO, replace by KGL1, case NFPWIDE=0
!        R. El Khatib 00-07-28 specific configuration 'G' for buffer 2
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


!     DUMMY (INPUT):
INTEGER_M,INTENT(IN) :: KFLDFPB,KDYN,KPHY,KAFPB1
CHARACTER*1,INTENT(IN) :: CDCONF
REAL_B,INTENT(IN) :: PFPBUF1(KAFPB1,KFLDFPB,1)
!     LOCAL:
INTEGER_M :: ISTALAT(NDGSAFPH:NDGENFPH)
!     IPCT    : packet pointer of the working task
INTEGER_M :: IPCT

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDGUN, IDGUX, IDONE, IGLEN, IGLST, IPCTR, JGL, JGLLOC


!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS. 
!           ----------------------------

DO JGLLOC=NDGSAFPH,NDGENFPH
  ISTALAT(JGLLOC)=NFPOFF(JGLLOC)
ENDDO

!     ------------------------------------------------------------------



!*       2. HORIZONTAL INTERPOLATIONS
!           -------------------------

IPCT=1
CALL FPOSHOR(IPCT,1,NDGSAFPH,NDGENFPH,PFPBUF1,KAFPB1,&
             &KFLDFPB,KDYN,KPHY,ISTALAT,CDCONF)

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE HPOSLAG
