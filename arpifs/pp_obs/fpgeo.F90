SUBROUTINE FPGEO(KST,KEND,KFPROMA,PGNXO,PGNYO,PGMO,KFIELDS,PROW,&
                 &KFLDROW,CDCONF,LD3D,CD2,KFPCOD)


#include "tsmbkind.h"

USE YOMAFN   , ONLY : TFP_U    ,TFP_V    ,TFP_VOR  ,TFP_DIV  ,TFP_ABS  ,&
           &TFP_STD  ,TFP_SHD  ,TFP_UJET ,TFP_VJET ,CNCUSS   ,CNCVSS   ,&
           &CNCUGW   ,CNCVGW   ,CNCCVU   ,CNCCVV   ,CNX10U   ,CNX10V   ,&
           &CNXCVU   ,CNXCVV   ,CNXUGST  ,CNXVGST  ,CNPADOU  ,CNPADOV  ,&
           &CNXTUU   ,CNXTUV   ,CNXGDU   ,CNXGDV

#ifdef DOC

!**** *FPGEO*  - Full- POS geometry of output

!     PURPOSE.
!     --------
!        Transform the post-processed fields into the output geometry

!**   INTERFACE.
!     ----------
!       *CALL* *FPGEO*

!        EXPLICIT ARGUMENTS
!        --------------------
!       INPUT : 
!     KST    : first output point in row
!     KEND   : last output point in row
!     KFPROMA: length of the output subrow
!     PGNXO  : output X-component of rotation matrix devided by map factor
!     PGNYO  : output Y-component of rotation matrix devided by map factor
!     PGMO   : output map factor **2
!     KFIELDS: number of fields to treat
!     KFLDROW: max. number of fields in row
!     CDCONF : configuration of work
!     LD3D   : .TRUE. if the field is 3D ; else 2D
!     CD2    : name of 2D field for physics
!     KFPCOD : internal code of fields for dynamics for the moment
!       INPUT/OUTPUT : 
!     PROW   : modified output row

!        IMPLICIT ARGUMENTS
!        --------------------
!          None

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        R. El Khatib : 98-09-18 CDCONF rather than KFIELDS/KFIELDS
!        R. El Khatib : Support for gusts ; remove bottom level wind ; no hard-coded names
!        R. El Khatib : 00-08-07 conf 'G' for auxilary surface fields
!        R. El Khatib : 00-08-18 derived types
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M,   INTENT(IN) :: KST, KEND, KFPROMA, KFIELDS, KFLDROW
REAL_B,      INTENT(IN) :: PGNXO(KFPROMA), PGNYO(KFPROMA)
REAL_B,      INTENT(IN) :: PGMO(KFPROMA)
LOGICAL,   INTENT(IN) :: LD3D(KFIELDS)
CHARACTER, INTENT(IN) :: CD2(KFIELDS)*16, CDCONF
INTEGER_M, INTENT(IN) :: KFPCOD(KFLDROW)

REAL_B,   INTENT(INOUT) :: PROW(KFPROMA,KFLDROW)

REAL_B :: ZROW(KFPROMA,KFLDROW)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IJETU, IJETV, ILEVJET, ILEVWND, IU, IU10,&
             &IUAN, IUBL, IUCV, IUGD, IUGW, IUSS, IUTU, &
             &IUXC, IV, IV10, IVAN, IVBL, IVCV, IVGD, IVGW, &
             &IVSS, IVTU, IVXC, IWNDU, IWNDV, JF


!     ZROW   : provisional copy of PROW
!     ------------------------------------------------------------------

!*       1. PREPARATIONS
!           ------------

ZROW(KST:KEND,1:KFIELDS)=PROW(KST:KEND,1:KFIELDS)


IF (CDCONF /= 'P'.AND. CDCONF /='G') THEN

!*       2. DYNAMICS
!           --------

!       Locate vectors components : count U and V
  IWNDU=0
  IWNDV=0
  IJETU=0
  IJETV=0
  DO JF=1,KFIELDS
    IF (LD3D(JF)) THEN
      IF (KFPCOD(JF) == TFP_U%ICOD) THEN
        IWNDU=IWNDU+1
      ELSEIF(KFPCOD(JF) == TFP_V%ICOD) THEN
        IWNDV=IWNDV+1
      ENDIF
    ELSE
      IF(KFPCOD(JF) == TFP_UJET%ICOD) THEN
        IJETU=IJETU+1
      ELSEIF(KFPCOD(JF) == TFP_VJET%ICOD) THEN
        IJETV=IJETV+1
      ENDIF
    ENDIF
  ENDDO
  IF (IWNDU /= IWNDV) THEN
    CALL ABOR1(' FPGEO : U OR V MISSING ')
  ELSE
    ILEVWND=IWNDU
  ENDIF
  IF (IJETU /= IJETV) THEN
    CALL ABOR1(' FPGEO : U JET OR V JET MISSING ')
  ELSE
    ILEVJET=IJETU
  ENDIF

!       Loop to modify fields : 
  DO JF=1,KFIELDS
    IF (LD3D(JF)) THEN
      IF ((KFPCOD(JF) == TFP_STD%ICOD).OR.&
       &(KFPCOD(JF) == TFP_SHD%ICOD).OR.&
       &(KFPCOD(JF) == TFP_VOR%ICOD).OR.&
       &(KFPCOD(JF) == TFP_DIV%ICOD).OR.&
       &(KFPCOD(JF) == TFP_ABS%ICOD)) THEN
        PROW(KST:KEND,JF)=ZROW(KST:KEND,JF)*PGMO(KST:KEND)
      ELSEIF (KFPCOD(JF) == TFP_U%ICOD) THEN
        IU=JF
        IV=JF+ILEVWND
        PROW(KST:KEND,JF)=ZROW(KST:KEND,IU)*PGNYO(KST:KEND)&
         &+ZROW(KST:KEND,IV)*PGNXO(KST:KEND)
      ELSEIF (KFPCOD(JF) == TFP_V%ICOD) THEN
        IV=JF
        IU=JF-ILEVWND
        PROW(KST:KEND,JF)=ZROW(KST:KEND,IV)*PGNYO(KST:KEND)&
         &-ZROW(KST:KEND,IU)*PGNXO(KST:KEND)
      ENDIF
    ELSE
      IF (KFPCOD(JF) == TFP_UJET%ICOD) THEN
        IU=JF
        IV=JF+ILEVJET
        PROW(KST:KEND,JF)=ZROW(KST:KEND,IU)*PGNYO(KST:KEND)&
         &+ZROW(KST:KEND,IV)*PGNXO(KST:KEND)
      ELSEIF (KFPCOD(JF) == TFP_VJET%ICOD) THEN
        IV=JF
        IU=JF-ILEVJET
        PROW(KST:KEND,JF)=ZROW(KST:KEND,IV)*PGNYO(KST:KEND)&
         &-ZROW(KST:KEND,IU)*PGNXO(KST:KEND)
      ENDIF
    ENDIF
  ENDDO

ELSE

!*       3. PHYSICS
!           -------

!       Locate vectors components : 
  IUSS=-999
  IVSS=-999
  IUGW=-999
  IVGW=-999
  IUCV=-999
  IVCV=-999
  IU10=-999
  IV10=-999
  IUXC=-999
  IVXC=-999
  IUTU=-999
  IVTU=-999
  IUGD=-999
  IVGD=-999
  IUBL=-999
  IVBL=-999
  IUAN=-999
  IVAN=-999
  DO JF=1,KFIELDS
    IF     (CD2(JF) == CNCUSS) THEN
      IUSS=JF
    ELSEIF (CD2(JF) == CNCVSS) THEN
      IVSS=JF
    ELSEIF (CD2(JF) == CNCUGW) THEN
      IUGW=JF
    ELSEIF (CD2(JF) == CNCVGW) THEN
      IVGW=JF
    ELSEIF (CD2(JF) == CNCCVU) THEN
      IUCV=JF
    ELSEIF (CD2(JF) == CNCCVV) THEN
      IVCV=JF
    ELSEIF (CD2(JF) == CNX10U) THEN
      IU10=JF
    ELSEIF (CD2(JF) == CNX10V) THEN
      IV10=JF
    ELSEIF (CD2(JF) == CNXCVU) THEN
      IUXC=JF
    ELSEIF (CD2(JF) == CNXCVV) THEN
      IVXC=JF
    ELSEIF (CD2(JF) == CNXTUU) THEN
      IUTU=JF
    ELSEIF (CD2(JF) == CNXTUV) THEN
      IVTU=JF
    ELSEIF (CD2(JF) == CNXGDU) THEN
      IUGD=JF
    ELSEIF (CD2(JF) == CNXGDV) THEN
      IVGD=JF
    ELSEIF (CD2(JF) == CNPADOU) THEN
      IUAN=JF
    ELSEIF (CD2(JF) == CNPADOV) THEN
      IVAN=JF
    ELSEIF (CD2(JF) == CNXUGST) THEN
      IUBL=JF
    ELSEIF (CD2(JF) == CNXVGST) THEN
      IVBL=JF
    ENDIF
  ENDDO

  IF (IUSS > 0.AND.IVSS > 0) THEN
    PROW(KST:KEND,IUSS)=ZROW(KST:KEND,IUSS)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IVSS)*PGNXO(KST:KEND)
    PROW(KST:KEND,IVSS)=ZROW(KST:KEND,IVSS)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IUSS)*PGNXO(KST:KEND)
  ELSEIF (IUSS*IVSS < 0) THEN
    CALL ABOR1(' FPGEO : IUSS OR IVSS MISSING ')
  ENDIF
  IF (IUGW > 0.AND.IVGW > 0) THEN
    PROW(KST:KEND,IUGW)=ZROW(KST:KEND,IUGW)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IVGW)*PGNXO(KST:KEND)
    PROW(KST:KEND,IVGW)=ZROW(KST:KEND,IVGW)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IUGW)*PGNXO(KST:KEND)
  ELSEIF (IUSS*IVSS < 0) THEN
    CALL ABOR1(' FPGEO : IUSS OR IVSS MISSING ')
  ENDIF
  IF (IUCV > 0.AND.IVCV > 0) THEN
    PROW(KST:KEND,IUCV)=ZROW(KST:KEND,IUCV)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IVCV)*PGNXO(KST:KEND)
    PROW(KST:KEND,IVCV)=ZROW(KST:KEND,IVCV)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IUCV)*PGNXO(KST:KEND)
  ELSEIF (IUCV*IVCV < 0) THEN
    CALL ABOR1(' FPGEO : IUCV OR IVCV MISSING ')
  ENDIF
  IF (IU10 > 0.AND.IV10 > 0) THEN
    PROW(KST:KEND,IU10)=ZROW(KST:KEND,IU10)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IV10)*PGNXO(KST:KEND)
    PROW(KST:KEND,IV10)=ZROW(KST:KEND,IV10)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IU10)*PGNXO(KST:KEND)
  ELSEIF (IU10*IV10 < 0) THEN
    CALL ABOR1(' FPGEO : IU10 OR IV10 MISSING ')
  ENDIF
  IF (IUXC > 0.AND.IVXC > 0) THEN
    PROW(KST:KEND,IUXC)=ZROW(KST:KEND,IUXC)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IVXC)*PGNXO(KST:KEND)
    PROW(KST:KEND,IVXC)=ZROW(KST:KEND,IVXC)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IUXC)*PGNXO(KST:KEND)
  ELSEIF (IUXC*IVXC < 0) THEN
    CALL ABOR1(' FPGEO : IUXC OR IVXC MISSING ')
  ENDIF
  IF (IUTU > 0.AND.IVTU > 0) THEN
    PROW(KST:KEND,IUTU)=ZROW(KST:KEND,IUTU)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IVTU)*PGNXO(KST:KEND)
    PROW(KST:KEND,IVTU)=ZROW(KST:KEND,IVTU)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IUTU)*PGNXO(KST:KEND)
  ELSEIF (IUTU*IVTU < 0) THEN
    CALL ABOR1(' FPGEO : IUTU OR IVTU MISSING ')
  ENDIF
  IF (IUGD > 0.AND.IVGD > 0) THEN
    PROW(KST:KEND,IUGD)=ZROW(KST:KEND,IUGD)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IVGD)*PGNXO(KST:KEND)
    PROW(KST:KEND,IVGD)=ZROW(KST:KEND,IVGD)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IUGD)*PGNXO(KST:KEND)
  ELSEIF (IUGD*IVGD < 0) THEN
    CALL ABOR1(' FPGEO : IUGD OR IVGD MISSING ')
  ENDIF
  IF (IUBL > 0.AND.IVBL > 0) THEN
    PROW(KST:KEND,IUBL)=ZROW(KST:KEND,IUBL)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IVBL)*PGNXO(KST:KEND)
    PROW(KST:KEND,IVBL)=ZROW(KST:KEND,IVBL)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IUBL)*PGNXO(KST:KEND)
  ELSEIF (IUBL*IVBL < 0) THEN
    CALL ABOR1(' FPGEO : IUBL OR IVBL MISSING ')
  ENDIF
  IF (IUAN > 0.AND.IVAN > 0) THEN
    PROW(KST:KEND,IUAN)=ZROW(KST:KEND,IUAN)*PGNYO(KST:KEND)&
     &+ZROW(KST:KEND,IVAN)*PGNXO(KST:KEND)
    PROW(KST:KEND,IVAN)=ZROW(KST:KEND,IVAN)*PGNYO(KST:KEND)&
     &-ZROW(KST:KEND,IUAN)*PGNXO(KST:KEND)
  ELSEIF (IUAN*IVAN < 0) THEN
    CALL ABOR1(' FPGEO : IUAN OR IVAN MISSING ')
  ENDIF

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE FPGEO
