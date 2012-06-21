SUBROUTINE WRGRIDUA(KFILE)

#include "tsmbkind.h"

USE YOMAFN   , ONLY : TFP_Q    ,TFP_W    ,TFP_S    ,TFP_CLF  ,TFP_O3MX
USE YOMDIM   , ONLY : LGPQ     ,LGPL     ,LGPI     ,LGPA     ,&
            &LGPO3    ,NFLEVG   ,NFGPUA   ,NPROMA
USE YOMGEM   , ONLY : NGPTOT
USE YOMGPUAB , ONLY : GPUABUF

#ifdef DOC

!**** *WRGRIDUA*  - Write the upper air grid-point fields in FA

!     Purpose.
!     --------
!           Write out the upper air gridpoint fields of the model
!           in FA file.

!**   Interface.
!     ----------
!        *CALL* *WRGRIDUA

!        Explicit arguments :  
!        ------------------

!        KFILE : an indicator for which  file is to be read         

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------


!     Reference.
!     ----------
!        SUGRIDUA & EXTGPF CY24


!     Author.
!     -------
!        *Meteo-France*

!     Modifications.
!     --------------
!        Original : 01-03-21 S. Ivatek-Sahdan
!        Modified :
!          02-09-30 P. Smolikova - interface to INI2SCAN2M for d4 in NH
!
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

REAL_B :: ZGPP(NPROMA,NFGPUA)
INTEGER_M, INTENT(IN) :: KFILE

!     IGPQ : pointers for gridpoint specific humidity     
!     IGPL : pointers for gridpoint liquid water     
!     IGPI : pointers for gridpoint solid water    
!     IGPA : pointers for gridpoint cloud fraction
!     IGPO3: pointers for gridpoint ozone

REAL_B :: ZGPFIELDS(NGPTOT,NFGPUA)
CHARACTER*4 CLGPPREF(NFGPUA)
CHARACTER*12 CLGPSUFF(NFGPUA)
CHARACTER*1 CLCONF
INTEGER_M :: IGPLEV(NFGPUA)
INTEGER_M :: ILEVS(NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IAT1, IFLDSGT1, IGPA, IGPI, IGPL, IGPO3,&
             &IGPQ, IGPUA, IGT1, IIT1, ILT1, IO3T1, IPTGP, &
             &IQT1, ISPD1, ISPT1, ISVD1, ISVT1, ITPP, ITT1, &
             &IUT1, IVT1, IVVELPP, JF, JLEV, &
             &IST, IPCT, JKGLO, IEND, JROF, INUL

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLHFP

INTERFACE
#include "sc2rdg.h"
END INTERFACE

!      -----------------------------------------------------------

!*       1.    SETUP DESCRIPTORS ARRAYS
!              ------------------------

!*       1.1    Set up pointers

CLCONF='0'
LLHFP=.FALSE.
CALL INI2SCAN2M(CLCONF,LLHFP,IGT1,IUT1,IVT1,ISPT1,ITT1,IQT1,IO3T1,&
 &ILT1,IIT1,IAT1,ISPD1,ISVD1,ISVT1,IVVELPP,ITPP,IGPUA,IFLDSGT1,INUL,INUL)

!*       1.2    Set up descriptor

DO JLEV=1,NFLEVG
  ILEVS(JLEV)=JLEV
ENDDO
IPTGP=1

!     Humidity : 
IF (LGPQ) THEN
  IGPQ=IQT1-IGPUA+1
  CLGPPREF(IGPQ:IGPQ+NFLEVG-1)='S   '
  IGPLEV  (IGPQ:IGPQ+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPQ:IGPQ+NFLEVG-1)=TFP_Q%CLNAME(1:12)
  IPTGP=IPTGP+NFLEVG
ENDIF

!     Liquid water : 
IF (LGPL) THEN
  IGPL=ILT1-IGPUA+1
  CLGPPREF(IGPL:IGPL+NFLEVG-1)='S   '
  IGPLEV  (IGPL:IGPL+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPL:IGPL+NFLEVG-1)=TFP_W%CLNAME(1:12)
  IPTGP=IPTGP+NFLEVG
ENDIF

!     Ice : 
IF (LGPI) THEN
  IGPI=IIT1-IGPUA+1
  CLGPPREF(IGPI:IGPI+NFLEVG-1)='S   '
  IGPLEV  (IGPI:IGPI+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPI:IGPI+NFLEVG-1)=TFP_S%CLNAME(1:12)
  IPTGP=IPTGP+NFLEVG
ENDIF

!     Cloud fraction : 
IF (LGPA) THEN
  IGPA=IAT1-IGPUA+1
  CLGPPREF(IGPA:IGPA+NFLEVG-1)='S   '
  IGPLEV  (IGPA:IGPA+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPA:IGPA+NFLEVG-1)=TFP_CLF%CLNAME(1:12)
  IPTGP=IPTGP+NFLEVG
ENDIF

!     Ozone : 
IF (LGPO3) THEN
  IGPO3=IO3T1-IGPUA+1
  CLGPPREF(IGPO3:IGPO3+NFLEVG-1)='S   '
  IGPLEV  (IGPO3:IGPO3+NFLEVG-1)=ILEVS(1:NFLEVG)
  CLGPSUFF(IGPO3:IGPO3+NFLEVG-1)=TFP_O3MX%CLNAME(1:12)
  IPTGP=IPTGP+NFLEVG
ENDIF

IF (IPTGP-1 /= NFGPUA) THEN
  CALL ABOR1('WRGRIDUA : INTERNAL ERROR')
ENDIF

!*       2.    READ BUFFER/WORKFILE
!              ---------------------

IST=1
IPCT=1
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  CALL SC2RDG(GPUABUF,IPCT,JKGLO,IST,IEND,ZGPP)
  DO JF=1,NFGPUA
    DO JROF=IST,IEND
      ZGPFIELDS(JROF+JKGLO-1,JF)=ZGPP(JROF,JF)
    ENDDO
  ENDDO
ENDDO


!*       3.    DISTRIBUTE AND WRITE GRID-POINT FIELDS
!              --------------------------------------

CALL WRGP2FA(ZGPFIELDS,CLGPPREF,IGPLEV,CLGPSUFF,NFGPUA,KFILE)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE WRGRIDUA
