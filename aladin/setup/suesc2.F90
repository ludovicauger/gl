SUBROUTINE SUESC2

!**** *SUESC2*   - Initialize control of scan2 (calc in gridpoint space)
!                  for Lateral boundary coupling fields of ALADIN
!                  Called after SUSC2
!     Purpose.
!     --------
!           Initialize YEMIOS and YEMGT3B, the common that controls the
!           multi-tasking and buffer usage in the grid-point
!           calculations under SCAN2MSM for LBC  of ALADIN

!**   Interface.
!     ----------
!        *CALL* *SUESC2*

!        Explicit arguments : None
!        --------------------

!     Method.
!     -------
!       Rewrite the ancien SUESC2 for passing to AL06

!     Externals.
!     ----------
!     Reference.
!     ----------

!     Author.
!     -------
!        V. Ducrocq  *CNRM/GMAP* METEO-FRANCE

!     Modifications.
!     --------------
!        Original : 92-07-02
!        Modified : 99-03-30 R. El Khatib SP3UBC
!        Modified : 00-01-05 C. Fischer modify default initialization for nstagnb
!        Modified : 00-10-23 C. Fischer change GPNHBUF to gridpoint_buffer type
!        Modified : 01-03-14 M. Szczech Phasing ->AL15 ( + no more lmessp)
!        Modified : 02-04-09 A. Bogatchev correct number of arguments for 
!                               ALLOCATE_GRIDPOINT_BUFFER
!        Modified : 02-09-06 C. Moussy(JMA): modify the size of GT3BUF for tendency coupling 
!        Modified : 03-04-04 P. Termonia implement Radnoti's new coupling design
!        Modified : 03-05-16 R. Brozkova length of GT3 when GPUA arrays
!        Modified : 03-10-01 C.Moussy  allocation of GMVCPL, GMVSCPL,GFLCPL 
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMLUN   , ONLY : NULOUT
USE YOMDIM   , ONLY : NDGSAL   ,NDGENL   ,NFLEVG   ,NFGPNH   ,&
            &NDGUXG   ,NDLUNG   ,NDLUXG   ,NSPEC2  ,NPROMA, NGPBLKS
USE YEMDIM   , ONLY : NBZONG   ,NBZONL   ,NG3D3    ,NG2D3    ,LECOBI, NGALEF
USE YEMDYN   , ONLY : NDIMCPL
USE YOMCT0   , ONLY : NCONF    ,NSTOP    ,LNHDYN   ,&
            &NPRINTLEV,LALLOPR, LTENC   ,LALLTC
USE YEMCT0   , ONLY : LQCPL
USE YOMGEM   , ONLY : NLOEN    ,NGPTOT
USE YEMIOS   , ONLY : NPCKFGN  ,NEXPBGN
USE YEMGT3B  , ONLY : NLATGPP  ,NLONGPP, NLATGT3, NLONGT3,  &
            &EALFAGT3 ,GMGT3    ,      &
            &NEDLST   ,NSP3UBC  ,SP3UBC, GMVCPL,GFLCPL, GMVSCPL
USE YEMGNHB  , ONLY : GPNHBUF
USE YOMINI   , ONLY : NEINI
USE YOMMP    , ONLY : MYSETB   ,NSTA     ,NONL     ,MYLATS   ,NPTRFLOFF
USE YOMDYN   , ONLY : NRUBC
USE GRIDPOINT_BUFFERS , ONLY : gridpoint_buffer ,&
                             & ALLOCATE_GRIDPOINT_BUFFER
USE YEMBICU  , ONLY : EALFA
USE YOMGC    , ONLY : GM

USE  YOMGMV  , ONLY : YT0


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IEND, IFLDS3B, IGL1, IGL2, IGLG, ILEN, IST,&
             &IW, JGL, JJPCT,  IWS,  JLON, ILONG, IPROMA, IGPBLKS,IGPTOT,IDLST

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLP


!     ------------------------------------------------------------------

!     1. INITIALISATIONS
!     ------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR

ALLOCATE(NLONGPP(NPROMA,NGPBLKS))
IF (LLP) THEN
  WRITE(NULOUT,9990) 'NLONGPP ',SIZE(NLONGPP ),SHAPE(NLONGPP )
ENDIF
ALLOCATE(NLATGPP(NPROMA,NGPBLKS))
IF (LLP) THEN
  WRITE(NULOUT,9990) 'NLATGPP ',SIZE(NLATGPP ),SHAPE(NLATGPP )
ENDIF
! 2. Computation of NLATGPP,NLONGPP:
! ---------------------------------- 
NLATGPP(:,:)=-99999
NLONGPP(:,:)=-99999
IPROMA=0
IGPBLKS=1
DO JGL=NDGSAL,NDGENL
IGLG=MYLATS(JGL)
DO JLON=1,NONL(NPTRFLOFF+JGL,MYSETB)
  ILONG=NSTA(NPTRFLOFF+JGL,MYSETB)+JLON-1
  IPROMA=IPROMA+1
  IF (IPROMA > NPROMA) THEN
      IPROMA=1
      IGPBLKS=IGPBLKS+1
  ENDIF
  NLATGPP(IPROMA,IGPBLKS)=IGLG
  NLONGPP(IPROMA,IGPBLKS)=ILONG
ENDDO
ENDDO
IF (IGPBLKS /= NGPBLKS) CALL ABOR1("SUESC2: CONFLICT IN NGPBLKS")

! 2.1 Comp. of NEDLST, NLATGT3 NLONGT3

NEDLST=0
DO JGL=NDGSAL,NDGENL
    IGLG=MYLATS(JGL)
    DO JLON=1,NONL(NPTRFLOFF+JGL,MYSETB)
        ILONG=NSTA(NPTRFLOFF+JGL,MYSETB)+JLON-1
        IF (ILONG.LE.NBZONL.OR.ILONG.GT.NDLUXG-NBZONL.OR.IGLG.LE.NBZONG.OR.IGLG.GT.NDGUXG-NBZONG) THEN
!                 point is outside C-zone==>it shouldbe coupled
                  NEDLST=NEDLST+1
        ENDIF
    ENDDO
ENDDO
ALLOCATE(NLATGT3(NEDLST))
IF (LLP) THEN
   WRITE(NULOUT,9990) 'NLATGT3 ',SIZE(NLATGT3 ),SHAPE(NLATGT3 ) 
ENDIF
ALLOCATE(NLONGT3(NEDLST))
IF (LLP) THEN
   WRITE(NULOUT,9990) 'NLONGT3 ',SIZE(NLONGT3 ),SHAPE(NLONGT3 )
ENDIF
ALLOCATE(GMGT3(NEDLST))
IF (LLP) THEN
   WRITE(NULOUT,9990) 'GMGT3 ',SIZE(GMGT3 ),SHAPE(GMGT3 )
ENDIF
ALLOCATE(EALFAGT3(NEDLST,NGALEF))
IF (LLP) THEN
   WRITE(NULOUT,9990) 'EALFAGT3 ',SIZE(EALFAGT3 ),SHAPE(EALFAGT3 )
ENDIF
IDLST=0
DO JGL=NDGSAL,NDGENL
    IGLG=MYLATS(JGL)
    DO JLON=1,NONL(NPTRFLOFF+JGL,MYSETB)
        ILONG=NSTA(NPTRFLOFF+JGL,MYSETB)+JLON-1
        IF (ILONG.LE.NBZONL.OR.ILONG.GT.NDLUXG-NBZONL.OR.IGLG.LE.NBZONG.OR.IGLG.GT.NDGUXG-NBZONG) THEN
!                   point is outside C-zone==>it shouldbe coupled
                    IDLST=IDLST+1
                    NLATGT3(IDLST)=IGLG
                    NLONGT3(IDLST)=ILONG
        ENDIF
    ENDDO
ENDDO
IGPTOT=0
IDLST=0
DO JGL=NDGSAL,NDGENL
   IGLG=MYLATS(JGL)
   DO JLON=1,NONL(NPTRFLOFF+JGL,MYSETB)
       ILONG=NSTA(NPTRFLOFF+JGL,MYSETB)+JLON-1
       IGPTOT=IGPTOT+1
       IF (ILONG.LE.NBZONL.OR.ILONG.GT.NDLUXG-NBZONL.OR.IGLG.LE.NBZONG.OR.IGLG.GT.NDGUXG-NBZONG) THEN
!                   point is outside C-zone==>it shouldbe coupled
             IDLST=IDLST+1
             EALFAGT3(IDLST,:)=EALFA(IGPTOT,:)
             GMGT3(IDLST)=GM(IGPTOT)
       ENDIF
   ENDDO
ENDDO


!     3.  GMVCPL,GMVSCPL,GFLCPL, SP3UBC
!     ---------------------------

IF (LQCPL) THEN
  IW=3
  IWS=3
ELSEIF (LTENC.AND.LALLTC) THEN
  IW=3
  IWS=2 
ELSE
  IW=2
  IWS=2
ENDIF
IF (NRUBC == 2) THEN
!       Use spectral boundary data of eta star
  NSP3UBC=1
ELSE
  NSP3UBC=0
ENDIF

ALLOCATE(SP3UBC(NSPEC2,NSP3UBC,IWS))
ALLOCATE (GMVSCPL(NEDLST,YT0%NDIMS,IW)) 
ALLOCATE (GMVCPL(NEDLST,NFLEVG,YT0%NDIM,IW)) 
ALLOCATE (GFLCPL(NEDLST,NFLEVG,NDIMCPL,IW)) 
IF (LLP) THEN
  WRITE(NULOUT,9990) 'SP3UBC   ',SIZE(SP3UBC   ),SHAPE(SP3UBC   )
  WRITE(NULOUT,9990) 'GMVCPL   ',SIZE(GMVCPL   ),SHAPE(GMVCPL   )
  WRITE(NULOUT,9990) 'GMVSCPL  ',SIZE(GMVSCPL   ),SHAPE(GMVSCPL   )
  WRITE(NULOUT,9990) 'GFLCPL   ',SIZE(GFLCPL   ),SHAPE(GFLCPL   )
ENDIF
!     4. NON HYDROSTATIC GRID POINT BUFFER
!        ---------------------------------
!cf nota bene: the nstagnb pointer is set from NDGSAG to NDGUXG in shared memory
!   but only for NDGSAL = 1 in distributed memory. and this is general for all
!   these pointer arrays (see suallo for NSTAGT0B etc...). it works because
!   scan2mdm successively writes and reads chuncks of NPROMA size into the
!   corresponding gridpoint buffers, so only one
!   starting address is needed for each processor.

IF (LNHDYN.AND.(NSTOP > 0.OR.NEINI /= 0)) THEN
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GPNHBUF',GPNHBUF,NFGPNH,NPCKFGN)
ELSE
  CALL ALLOCATE_GRIDPOINT_BUFFER ('GPNHBUF',GPNHBUF,0,NPCKFGN)
ENDIF
9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

RETURN
END SUBROUTINE SUESC2
