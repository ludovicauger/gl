SUBROUTINE FPCLIPHY(KFIELDS,KST,KEND,PROW,KFLDROW,KFPROMA,LDCLI,&
                    &PCLI,KFLDCLI,CDNAME)

#include "tsmbkind.h"

USE YOMRFPDS , ONLY : MFPLSMO  ,MFPFISO  ,MFPALBO  ,MFPEMIO  ,&
            &MFPIVEGO ,MFPRSMINO,MFPARGO  ,MFPSABO  ,MFPD2O   ,&
            &MFPDEVO  ,MFPVEGO  ,MFPGZ0O  ,MFPANIO  ,MFPDIRO  ,&
            &MFPLAIO  ,MFPZ0HO  ,MFPBSRO  ,MFPBAALO ,MFPALSO  ,MFPALVO
USE YOMAFN   , ONLY : CNLSM    ,CNGFIS   ,CNAL     ,&
            &CNEMIS   ,CNVEG    ,CNRSMIN  ,CNARG    ,CNSAB    ,&
            &CND2     ,CNSDOG   ,CNIVEG   ,CNSR     ,CNACOT   ,&
            &CNPADOU  ,CNPADOV  ,CNDPAT   ,CNLAI    ,CNZ0H    ,&
            &CNBSR    ,CNBAAL   ,CNALS    ,CNALV

#ifdef DOC

!**** *FPCLIPHY*  - FULL-POS writer of the output climatology

!     PURPOSE.
!     --------
!        To write the output climatology in the post-processing buffers
!        and initialize a logical climatological mask

!**   INTERFACE.
!     ----------
!       *CALL* *FPCLIPHY*

!        EXPLICIT ARGUMENTS
!        --------------------

!        INPUT:
!         KFIELDS: number of fields to treat in output row.
!         KST    : first output point in row.
!         KEND   : last output point in row.
!         KFLDROW: total number of fields in row.
!         KFPROMA: length of the output row.
!         PCLI   : output climatology row
!         KFLDCLI: total number of fields in climatology row
!         CDNAME : name of the fields to treat

!        OUTPUT:
!         LDCLI : logical mask : .TRUE. if the climatological 
!                  field has been written
!         PROW   : output fields row

!        IMPLICIT ARGUMENTS
!        --------------------
!          See module above

!     METHOD.
!     -------
!          Scan the request ; if it is a climatological field
!          and the corresponding climatology is at disposal, 
!          then fill the row and set the logical mask to .TRUE.

!     EXTERNALS.
!     ----------
!      None

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 98-09-03 (partially from FPINTPHY)
!        R. El Khatib 00-04-05 Replace hard-coded names
!        D. Giard     00-10-25 Albedos of bare ground and vegetation
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M,   INTENT(IN) :: KFIELDS, KFLDROW, KST, KEND, KFPROMA
INTEGER_M,   INTENT(IN) :: KFLDCLI
REAL_B,      INTENT(IN) :: PCLI(KFPROMA,KFLDCLI)
CHARACTER, INTENT(IN) :: CDNAME(KFIELDS)*16

LOGICAL, INTENT(OUT) :: LDCLI(KFIELDS)
REAL_B,    INTENT(OUT) :: PROW(KFPROMA,KFLDROW)

REAL_B :: ZDUMM(KFPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JFLD

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLCONV, LLU, LLV


!     ------------------------------------------------------------------

!*       1. LOOP ON PHYSICAL FIELDS
!           -----------------------

LDCLI(:)=.TRUE.
DO JFLD=1,KFIELDS
  IF    (CDNAME(JFLD) == CNLSM.AND.MFPLSMO > 0) THEN
!         Land-sea mask
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPLSMO)
  ELSEIF(CDNAME(JFLD) == CNGFIS.AND.MFPFISO > 0) THEN
!         Surface geopotential
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPFISO)
  ELSEIF(CDNAME(JFLD) == CNAL.AND.MFPALBO > 0) THEN
!         Albedo
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPALBO)
  ELSEIF(CDNAME(JFLD) == CNEMIS.AND.MFPEMIO > 0) THEN
!         Emissivity
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPEMIO)
  ELSEIF(CDNAME(JFLD) == CNIVEG.AND.MFPIVEGO > 0) THEN
!         Index of vegetation
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPIVEGO)
  ELSEIF(CDNAME(JFLD) == CNRSMIN.AND.MFPRSMINO > 0) THEN
!         Stomatal minimum resistance
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPRSMINO)
  ELSEIF(CDNAME(JFLD) == CNARG.AND.MFPARGO > 0) THEN
!         Percentage of clay within soil
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPARGO)
  ELSEIF(CDNAME(JFLD) == CNSAB.AND.MFPSABO > 0) THEN
!         Percentage of sand within soil
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPSABO)
  ELSEIF(CDNAME(JFLD) == CND2.AND.MFPD2O > 0) THEN
!         Root depth
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPD2O)
  ELSEIF(CDNAME(JFLD) == CNSDOG.AND.MFPDEVO > 0) THEN
!         Standard deviation of surface geopotential
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPDEVO)
  ELSEIF(CDNAME(JFLD) == CNVEG.AND.MFPVEGO > 0) THEN
!         Vegetation
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPVEGO)
  ELSEIF(CDNAME(JFLD) == CNSR.AND.MFPGZ0O > 0) THEN
!         Roughness length times g
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPGZ0O)
  ELSEIF(CDNAME(JFLD) == CNACOT.AND.MFPANIO > 0) THEN
!         Anisotropy of orography
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPANIO)
  ELSEIF(CDNAME(JFLD) == CNDPAT.AND.MFPDIRO > 0) THEN
!         Direction of orography
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPDIRO)
  ELSEIF(CDNAME(JFLD) == CNLAI.AND.MFPLAIO > 0) THEN
!         Leaf area index         
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPLAIO)
  ELSEIF(CDNAME(JFLD) == CNZ0H.AND.MFPZ0HO > 0) THEN
!         Roughness length for heat times g
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPZ0HO)
  ELSEIF(CDNAME(JFLD) == CNBSR.AND.MFPBSRO > 0) THEN
!         Roughness length of bare surface, times g
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPBSRO)
  ELSEIF(CDNAME(JFLD) == CNBAAL.AND.MFPBAALO > 0) THEN
!         Bareground albedo (old)
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPBAALO)
  ELSEIF(CDNAME(JFLD) == CNALS.AND.MFPALSO > 0) THEN
!         Albedo of bare ground
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPALSO)
  ELSEIF(CDNAME(JFLD) == CNALV.AND.MFPALVO > 0) THEN
!         Albedo of vegetation
    PROW(KST:KEND,JFLD)=PCLI(KST:KEND,MFPALVO)
  ELSEIF (CDNAME(JFLD) == CNPADOU.AND.&
   &(MFPANIO > 0.AND.MFPDIRO > 0.AND.MFPDEVO > 0)) THEN
!         first component of vector
!            (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!         where sigma = standard deviation of orography
!               gamma = Anisotropy coefficient of topography
!               alpha = Direction of the principal axis of the topography
    LLCONV=.TRUE.
    LLU=.TRUE.
    LLV=.FALSE.
    CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLU,LLV,&
     &PCLI(1,MFPANIO),PCLI(1,MFPDIRO),PROW(1,JFLD),ZDUMM,&
     &PCLI(1,MFPDEVO))
  ELSEIF (CDNAME(JFLD) == CNPADOV.AND.&
   &(MFPANIO > 0.AND.MFPDIRO > 0.AND.MFPDEVO > 0)) THEN
!         Second component of vector
!            (sigma**2)*(1-gamma)/(1+gamma) * (cos(2*alpha),sin(2*alpha))
!         where sigma = standard deviation of orography
!               gamma = Anisotropy coefficient of topography
!               alpha = Direction of the principal axis of the topography
    LLCONV=.TRUE.
    LLU=.FALSE.
    LLV=.TRUE.
    CALL CVLANISO(KST,KEND,KFPROMA,LLCONV,LLU,LLV,&
     &PCLI(1,MFPANIO),PCLI(1,MFPDIRO),ZDUMM,PROW(1,JFLD),&
     &PCLI(1,MFPDEVO))
  ELSE
    LDCLI(JFLD)=.FALSE.
  ENDIF
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPCLIPHY
