SUBROUTINE CPG5(CDCONF,KGL1,KGL2,KNUMB,KSTGLO,KSLB2,PB1,PB2)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSUR   ,NDGSAG   ,NDGENG   ,&
            &NPROMA   ,LGPO3    ,LSPO3    ,NFLEVG
USE YOMCT0   , ONLY : NCONF    ,LMLTSK   ,LSLAG    ,&
            &LSIDG    ,LMESSP   ,LTWOTL
USE YOMCT2   , ONLY : NSTOP2
USE YOMCT3   , ONLY : NSTEP
USE YOMDYN   , ONLY : LADVF    ,L2TLFF   ,NVLAG
USE YOMGEM   , ONLY : NLOENG   ,RSTRET
USE YOMSC2   , ONLY : NSLBCT   ,NSTABUF  ,NDIST    ,NDIEND   ,&
            &NCIST    ,NCIEND   ,NBFPSL1  ,NBFPSL2  ,NLATPBF  ,&
            &NLOCKSL1 ,NLOCKSL2 ,NSLB1    ,NSLB2    ,NFLDSLB1 ,&
            &NFLDSLB2 ,NSLB1EV  ,NSLB2EV
USE YOMTRSL  , ONLY : NTRSLTYPE
USE PTRSLB1  , ONLY : RPARSL1  ,MSLB1U95 ,MSLB1V95 ,MSLB1SP95,&
            &MSLB1U05 ,MSLB1V05 ,MSLB1SP05,MSLB1UR05,MSLB1VR05,&
            &MSLB1T95 ,MSLB1Q95 ,MSLB1O395,MSLB1C95 ,MSLB1T05 ,&
            &MSLB1C05 ,MSLB1WR05,MSLBUF1
USE PTRSLB2  , ONLY : MSLB2U15 ,MSLB2V15 ,MSLB2URL5,&
            &MSLB2VRL5,MSLB2WRL5,MSLBUF2

#ifdef DOC

!**** *CPG5* - Grid point calculations - 3-D model.

!     Purpose.
!     --------
!           Grid point calculations in dynamics - 3-D MODEL.
!     ****  Either repeats some trajectory calculations for
!     ****  the adjoint of the semi-Lagrangian scheme - or
!     ****  reads them back from additional trajectory storage.

!**   Interface.
!     ----------
!        *CALL* *CPG5(...)

!        Explicit arguments :
!        --------------------

!        CDCONF    : configuration of work                       (I)
!        KGL1,KGL2 : first and last latitude of computations     (I)
!        KNUMB     : number of elements of arrays for which          
!                    computations are performed (MP version)     (I)
!        KSTGLO    : global offset (MP version)                  (I)
!        PB1       : SL buffer for quantities to be interpolated (O)
!        PB2       : Buffer for t+dt quantities                  (O)

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Calls RDSLTRAJ to get stored trajectory information.
!        Calls LACDYN if SL scheme.
!        Calls INIPEX,EXTMERB,EXTPOLB,MGETBUF if shared memory.
!        Is called by SCAN2MAD

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Clive Temperton *ECMWF* (after CPG25)

!     Modifications.
!     --------------
!        Original : 99-10-19
!        C.Temperton: 00-02-08: MSLB1C0 included for SL TL/AD
!         (for improved vectorization in the "update loop" in LARCINAD)
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE

!     EXTERNAL INTEGER FUNCTIONS
INTEGER_M, EXTERNAL :: MGETBUF



!     ------------------------------------------------------------------

!     DUMMY:
CHARACTER*1,INTENT(IN) ::  CDCONF
INTEGER_M,INTENT(IN) ::  KGL1
INTEGER_M,INTENT(IN) ::  KGL2
INTEGER_M,INTENT(IN) ::  KNUMB
INTEGER_M,INTENT(IN) ::  KSTGLO
INTEGER_M,INTENT(IN) ::  KSLB2 
REAL_B,INTENT(OUT) ::  PB1(NPROMA,NFLDSLB1,NSLB1)
REAL_B,INTENT(OUT) ::  PB2(NPROMA,NFLDSLB2,KSLB2)


!     LOCAL INTEGER SCALARS
INTEGER_M :: IB1, IB1Y, IB2, IEND, IENDC, IFLDSLB1, IPCT,&
             &IPCTY, IST, ISTC, IUSE, IUSEY, IX, IY, JGL, &
             &JLEV, JROF, IFIELDS

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLNEWB

!     LOCAL REAL SCALARS
REAL_B :: ZDUM


!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IPCT=NLATPBF(KGL1)

IF (LMESSP) THEN
  IST =1
  IEND=KNUMB
  ISTC =1
  IENDC=KNUMB
ELSE
  IST =NDIST(KGL1)
  IEND=NDIEND(KGL2)
  ISTC =NCIST(KGL1)
  IENDC=NCIEND(KGL2)
ENDIF

!     ------------------------------------------------------------------

!*       2.    INTERFACE TO GLOBAL ARRAYS.
!              ---------------------------

!*       2.4   LOCATE SEMI-LAGRANGIAN BUFFERS: COMPUTE "IB1" AND "IB2".

IF (LMESSP) THEN
  IB2 = (KSTGLO-1)/NPROMA+1
ELSE
  IUSE = NSLBCT(6,IPCT)
  IB2  = MGETBUF(IPCT,IUSE,NBFPSL2,NSLB2,NLOCKSL2,NSLB2EV,LMLTSK,LLNEWB)
ENDIF

IF (LSLAG) THEN
  IF (LMESSP) THEN
    IB1 = 1
  ELSE
    IUSE = NSLBCT(5,IPCT)+1     !!! Note "+1" !!!
    IB1  = MGETBUF(IPCT,IUSE,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
  ENDIF
ENDIF

!       * Preliminary fill buffers with zero.

PB1(IST:IEND,MSLBUF1:NFLDSLB1,IB1)=_ZERO_
PB2(IST:IEND,MSLBUF2:NFLDSLB2,IB2)=_ZERO_

IF (NTRSLTYPE == 1) THEN

  CALL ABOR1(' CPG5 - NTRSLTYPE=1 NOT CODED YET FOR 3-D MODEL')

ELSEIF (NTRSLTYPE == 2) THEN

  IFIELDS=14*NFLEVG+1
  IF (LADVF.AND.L2TLFF) IFIELDS=IFIELDS+2*NFLEVG
  IF (NVLAG == 1) IFIELDS=IFIELDS+NFLEVG+1
  IF (LGPO3.OR.LSPO3) IFIELDS=IFIELDS+NFLEVG
  CALL RDSLTRAJ(NSTEP,IST,IEND,KSTGLO,IPCT,IFIELDS,&
   &ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,ZDUM,&
   &PB1(1,MSLB1U95+1,IB1) ,PB1(1,MSLB1V95+1,IB1) ,&
   &PB1(1,MSLB1T95+1,IB1) ,PB1(1,MSLB1Q95+1,IB1) ,&
   &PB1(1,MSLB1O395+1,IB1) ,PB1(1,MSLB1C95+1,IB1) ,&
   &PB1(1,MSLB1U05+1,IB1) ,PB1(1,MSLB1V05+1,IB1) ,&
   &PB1(1,MSLB1T05+1,IB1) ,PB1(1,MSLB1C05+1,IB1) ,&
   &PB1(1,MSLB1SP95,IB1) ,PB1(1,MSLB1SP05,IB1) ,&
   &PB2(1,MSLB2U15,IB2) ,PB2(1,MSLB2V15,IB2) ,&
   &PB1(1,MSLB1UR05+1,IB1),PB1(1,MSLB1VR05+1,IB1) ,&
   &PB1(1,MSLB1WR05+1,IB1) ,&
   &PB2(1,MSLB2URL5,IB2) ,PB2(1,MSLB2VRL5,IB2) ,&
   &PB2(1,MSLB2WRL5,IB2) )

! Copy SP95 to C05 (multiple copies):
  DO JLEV=1,NFLEVG
    PB1(IST:IEND,MSLB1C05+JLEV,IB1)=PB1(IST:IEND,MSLB1SP95,IB1)
  ENDDO

ENDIF

!     ------------------------------------------------------------------

!*       8.    LATERAL BOUNDARY EXTRAPOLATIONS.
!              --------------------------------

IF(LSLAG.AND..NOT.LMESSP) THEN

  IFLDSLB1 = NFLDSLB1

  CALL EXTMERB(KGL1,KGL2,NPROMA,IFLDSLB1,NDGSAG,NDGENG,NSTABUF,&
   &NLOENG,PB1(1,MSLBUF1,IB1))

  DO JGL=KGL1,KGL2

    CALL INIPEX(JGL,NDGLG,NDGSUR,IX,IY)

    IF(IX /= -999)THEN
      IPCTY=NLATPBF(IY)
      IUSEY=NSLBCT(5,IPCTY)+1     !!! Note "+1" !!!
      IB1Y=MGETBUF(IPCTY,IUSEY,NBFPSL1,NSLB1,NLOCKSL1,NSLB1EV,LMLTSK,LLNEWB)
      PB1(:,:,IB1Y)=_ZERO_
      CALL EXTPOLB(IX,IY,NPROMA,IFLDSLB1,NSTABUF,NLOENG(IX),&
       &PB1(1,MSLBUF1,IB1),PB1(1,MSLBUF1,IB1Y),RPARSL1)

      CALL EXTMERB(IY,IY,NPROMA,IFLDSLB1,NDGSAG,NDGENG,&
       &NSTABUF,NLOENG,PB1(1,MSLBUF1,IB1Y))
    ENDIF

  ENDDO

ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE CPG5
