SUBROUTINE RADCLB(KLEV   ,KRLON  ,KRLONR ,KSPROMA,&
 & LDIR,&
 !------------------------               
 & PSALD  ,PSALP  ,PSALTE ,PSALTW ,PSCCNL ,PSCCNO,PSGELAM, PSGEMU,&
 & PSMU0  ,PSTS   ,PSSLM  ,PSBAS  ,PSTOP,&
 & PSHPR,&
 & PSHTI  ,PSAER  ,PSCLC,&
 & PSIWA  ,PSLWA  ,PSRWA  ,PSRRA,&
 & PSDP   ,PSOZ   ,PSPR   ,PSQS   ,PSTI,&
 !------------------------               
 & PSWV   ,PSTRSO ,PSLWFC,&
 & PSSWFC ,PSFRTH ,PSFRSO ,PSFRSOD,PSEMIT,&
 & PSSUDU ,PSUVDF ,PSPARF ,PSPARCF,PSTINCF &
 & )  

!**** *RADCLB* - LOAD BALANCE RADIATION COARSE GRID POINTS

!     Purpose.
!     --------
!              LOAD BALANCE RADIATION COARSE GRID POINTS WHEN LRADLB
!              IS TRUE AND NRINT>1.

!**   Interface.
!     ----------
!        *CALL* *RADCLB( ...

!        Explicit arguments : 
!        --------------------

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        George Mozdzynski 95-4-3

!     Modifications.
!     --------------
!        JJMorcrette 99-01-28 sunshine duration
!        JJMorcrette 9909     6 aerosol types
!        D.Dent      00-09-01 : convert from MPE to MPL
!        JJMorcrette 01-06-29 reordering aerosols
!        GMozdzynski 01-01-02 : make mailbox size safe
!        JJMorcrette 01-10-10 : CCNs
!        JJMorcrette 02-09-01 : PAR & UV
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        JJMorcrette 20060721 PP of clear-sky PAR and TOA incident solar radiation
!        JJMorcrette 20060620 : McICA
!        A.Bogatchev : 26-Oct-2007 removing of severe breaks of coding rools
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : NPROC
USE YOMLUN   , ONLY : NULOUT
USE YOMTAG   , ONLY : MTAGRCLB
USE YOMMP    , ONLY : NPRCIDS  ,NCOMBFLEN
USE YOERAD   , ONLY : NSW
USE YOMPRAD  , ONLY : NRIMAXT  ,NRIMAXLT ,NRLPRCS  ,NRIMAXLA ,&
 & NRIMAXLB ,NRIMAXLN, NRLBCHUNKS, NRLRCHUNKS ,&
 & NRLBPOINTS, NRLRPOINTS, NRLBDATA, NRLRDATA  
USE MPL_MODULE

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSPROMA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KRLON 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KRLONR 
LOGICAL           ,INTENT(IN)    :: LDIR 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSALD(KSPROMA,NSW) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSALP(KSPROMA,NSW) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSALTE(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSALTW(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCCNL(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCCNO(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGELAM(KSPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSGEMU(KSPROMA)
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSMU0(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSTS(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSSLM(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSBAS(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSTOP(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSHPR(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSHTI(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSAER(KSPROMA,6,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSCLC(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSIWA(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLWA(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSRWA(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSRRA(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSDP(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSOZ(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPR(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSQS(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSTI(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSWV(KSPROMA,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSTRSO(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSLWFC(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSSWFC(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSFRTH(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSFRSO(KSPROMA,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSFRSOD(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSEMIT(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSSUDU(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSUVDF(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPARF(KSPROMA) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PSPARCF(KSPROMA), PSTINCF(KSPROMA) 
REAL(KIND=JPRB),ALLOCATABLE :: ZBUF(:)

INTEGER(KIND=JPIM) :: ILBOFF(NRLPRCS)

INTEGER(KIND=JPIM) :: IBEG, IBUFLEN, IEND, ilrecv, IPOS,&
 & ircvid, ircvtg, IRECV, IRLONIS, IRLONIR, ISEND, ITAG, &
 & JJP, JK, JL, JN, JSW, ILEN, JCHUNK, IPOINTS  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "set2pe.intfb.h"

!     ------------------------------------------------------------------

! SIMPLE CONFIDENCE TEST

IF (LHOOK) CALL DR_HOOK('RADCLB',0,ZHOOK_HANDLE)
ALLOCATE( ZBUF(NCOMBFLEN))

IF( KRLON /= NRIMAXT )THEN
  WRITE(NULOUT,'(" RADCLB AT 100, INTERNAL ERROR 1",&
   & " KRLON=",I6," NRIMAXT=",I6)') KRLON,NRIMAXT  
  CALL ABOR1(' **RADCLB** AT 100, INTERNAL ERROR 1')
ENDIF
IF( NRIMAXT == NRIMAXLT .AND. NRLPRCS > 0 )THEN
  WRITE(NULOUT,'(" RADCLB AT 100, INTERNAL ERROR 2",&
   & " NRIMAXT=",I6," NRLPRCS=",I6)') NRIMAXT,NRLPRCS  
  CALL ABOR1(' **RADCLB** AT 100, INTERNAL ERROR 2')
ENDIF

! TEST IF NO LOAD BALANCING REQUIRED FOR THIS PROCESSOR

IF( NRIMAXT == NRIMAXLT )THEN
  KRLONR=NRIMAXT
ENDIF

IBUFLEN=SIZE(ZBUF)

IF( NRLPRCS > 0 )THEN
  ILBOFF(1)=0
  DO JJP=2,NRLPRCS
    ILBOFF(JJP)=ILBOFF(JJP-1)+NRIMAXLN(JJP-1)
  ENDDO
ENDIF

! DETERMINE WHETHER WE ARE LOAD-BALANCING OR RESTORING

IF( LDIR )THEN

! *************************
! * WE ARE LOAD-BALANCING *
! *************************

! LOOP OVER NUMBER OF MAILBOX SAFE SIZED CHUNKS

  IRLONIS=NRIMAXLT+1
  IRLONIR=NRIMAXT+1

  DO JCHUNK=1,NRLBCHUNKS

! ARE WE A SENDER

    IF( NRIMAXT > NRIMAXLT )THEN
      KRLONR=NRIMAXLT
      DO JJP=1,NRLPRCS
        IPOINTS=MIN(NRLBPOINTS,NRIMAXLN(JJP)-(JCHUNK-1)*NRLBPOINTS)
        IPOINTS=MAX(0,IPOINTS)
        IF( IPOINTS > 0 )THEN
          IPOS=0
          IBEG=IRLONIS+ILBOFF(JJP)+(JCHUNK-1)*NRLBPOINTS
          IEND=IBEG+IPOINTS-1

          DO JSW=1,NSW
            DO JL=IBEG,IEND
              ZBUF(IPOS+1)=PSALD (JL,JSW)
              ZBUF(IPOS+2)=PSALP (JL,JSW)
              IPOS=IPOS+2
            ENDDO
          ENDDO
  
          DO JL=IBEG,IEND
            ZBUF(IPOS+ 1)=PSALTE(JL)
            ZBUF(IPOS+ 2)=PSALTW(JL)
            ZBUF(IPOS+ 3)=PSCCNL (JL)
            ZBUF(IPOS+ 4)=PSCCNO (JL)
            ZBUF(IPOS+ 5)=PSMU0 (JL)
            ZBUF(IPOS+ 6)=PSTS  (JL)
            ZBUF(IPOS+ 7)=PSSLM (JL)
            ZBUF(IPOS+ 8)=PSFRSOD(JL)
            ZBUF(IPOS+ 9)=PSEMIT(JL)
            ZBUF(IPOS+10)=PSSUDU(JL)
            ZBUF(IPOS+11)=PSUVDF(JL)
            ZBUF(IPOS+12)=PSPARF(JL)
            ZBUF(IPOS+13)=PSBAS (JL)
            ZBUF(IPOS+14)=PSTOP (JL)
            ZBUF(IPOS+15)=PSGELAM(JL)
            ZBUF(IPOS+16)=PSGEMU(JL)
            ZBUF(IPOS+17)=PSPARCF(JL)
            ZBUF(IPOS+18)=PSTINCF(JL)
            IPOS=IPOS+18
          ENDDO
          DO JK=1,KLEV
            DO JL=IBEG,IEND
              ZBUF(IPOS+1)=PSCLC (JL,JK)
              ZBUF(IPOS+2)=PSIWA (JL,JK)
              ZBUF(IPOS+3)=PSLWA (JL,JK)
              ZBUF(IPOS+4)=PSDP  (JL,JK)
              ZBUF(IPOS+5)=PSOZ  (JL,JK)
              ZBUF(IPOS+6)=PSPR  (JL,JK)
              ZBUF(IPOS+7)=PSQS  (JL,JK)
              ZBUF(IPOS+8)=PSTI  (JL,JK)
              ZBUF(IPOS+9)=PSWV  (JL,JK)
              ZBUF(IPOS+10)=PSRWA (JL,JK)
              ZBUF(IPOS+11)=PSRRA (JL,JK)
              IPOS=IPOS+11
            ENDDO
          ENDDO
          DO JN=1,6
            DO JK=1,KLEV
              DO JL=IBEG,IEND
                ZBUF(IPOS+1)=PSAER (JL,JN,JK)
                IPOS=IPOS+1
              ENDDO
            ENDDO
          ENDDO
          DO JK=1,KLEV+1
            DO JL=IBEG,IEND
              ZBUF(IPOS+1)=PSHPR (JL,JK)
              ZBUF(IPOS+2)=PSHTI (JL,JK)
              ZBUF(IPOS+3)=PSTRSO(JL,JK)
              ZBUF(IPOS+4)=PSLWFC(JL,JK)
              ZBUF(IPOS+5)=PSSWFC(JL,JK)
              ZBUF(IPOS+6)=PSFRTH(JL,JK)
              ZBUF(IPOS+7)=PSFRSO(JL,JK)
              IPOS=IPOS+7
            ENDDO
          ENDDO
          IF( IPOS > IBUFLEN )THEN
            WRITE(NULOUT,'(" RADCLB At 180 IPOS > IBUFLEN,IPOS=",&
             & I6," IBUFLEN=",I6)') IPOS,IBUFLEN  
            CALL ABOR1(' **RADCLB** At 180 IPOS > IBUFLEN')
          ENDIF
          ITAG=mtagrclb+1
          CALL GSTATS(614,0)
          CALL SET2PE(ISEND,NRIMAXLA(JJP),NRIMAXLB(JJP),0,0)
          CALL MPL_SEND(ZBUF(1:IPOS),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
           & CDSTRING='RADCLB(L):')  
          CALL GSTATS(614,1)
        ENDIF
      ENDDO
    ENDIF
  
! ARE WE A RECEIVER

    IF( NRIMAXT < NRIMAXLT )THEN
      KRLONR=NRIMAXLT
      DO JJP=1,NRLPRCS
        IPOINTS=MIN(NRLBPOINTS,NRIMAXLN(JJP)-(JCHUNK-1)*NRLBPOINTS)
        IPOINTS=MAX(0,IPOINTS)
        IF( IPOINTS > 0 )THEN
          ITAG=mtagrclb+1
          CALL GSTATS(614,0)
          CALL SET2PE(IRECV,NRIMAXLA(JJP),NRIMAXLB(JJP),0,0)
          ILEN=IPOINTS*NRLBDATA
          CALL MPL_RECV(ZBUF(1:ILEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
           & KOUNT=ILRECV,KFROM=IRCVID,KRECVTAG=IRCVTG,CDSTRING='RADCLB(L):')  
          CALL GSTATS(614,1)
          IF( ILRECV == 0.OR.IRCVID /= nprcids(IRECV) .OR.IRCVTG /= ITAG )THEN
            WRITE(NULOUT,'(" RADCLB AT 200, ERROR IN RCV, ILRECV="&
             & ,I6," IRCVID=",I6," IRCVTG=",I6)')  
            CALL ABOR1(' **RADCLB** AT 200, ERROR IN RCV')
          ENDIF
          IPOS=0
          IBEG=IRLONIR+ILBOFF(JJP)+(JCHUNK-1)*NRLBPOINTS
          IEND=IBEG+IPOINTS-1
  
          DO JSW=1,NSW
            DO JL=IBEG,IEND
              PSALD (JL,JSW)=ZBUF(IPOS+1)
              PSALP (JL,JSW)=ZBUF(IPOS+2)
              IPOS=IPOS+2
            ENDDO
          ENDDO
    
          DO JL=IBEG,IEND
            PSALTE (JL)=ZBUF(IPOS+ 1)
            PSALTW (JL)=ZBUF(IPOS+ 2)
            PSCCNL (JL)=ZBUF(IPOS+ 3)
            PSCCNO (JL)=ZBUF(IPOS+ 4)
            PSMU0  (JL)=ZBUF(IPOS+ 5)
            PSTS   (JL)=ZBUF(IPOS+ 6)
            PSSLM  (JL)=ZBUF(IPOS+ 7)
            PSFRSOD(JL)=ZBUF(IPOS+ 8)
            PSEMIT (JL)=ZBUF(IPOS+ 9)
            PSSUDU (JL)=ZBUF(IPOS+10)
            PSUVDF (JL)=ZBUF(IPOS+11)
            PSPARF (JL)=ZBUF(IPOS+12)
            PSGELAM(JL)=ZBUF(IPOS+15)
            PSGEMU (JL)=ZBUF(IPOS+16)
            PSPARCF(JL)=ZBUF(IPOS+17)
            PSTINCF(JL)=ZBUF(IPOS+18)
            IPOS=IPOS+18
          ENDDO
          DO JK=1,KLEV
            DO JL=IBEG,IEND
              PSCLC (JL,JK)=ZBUF(IPOS+1)
              PSIWA (JL,JK)=ZBUF(IPOS+2)
              PSLWA (JL,JK)=ZBUF(IPOS+3)
              PSDP  (JL,JK)=ZBUF(IPOS+4)
              PSOZ  (JL,JK)=ZBUF(IPOS+5)
              PSPR  (JL,JK)=ZBUF(IPOS+6)
              PSQS  (JL,JK)=ZBUF(IPOS+7)
              PSTI  (JL,JK)=ZBUF(IPOS+8)
              PSWV  (JL,JK)=ZBUF(IPOS+9)
              PSRWA (JL,JK)=ZBUF(IPOS+10)
              PSRRA (JL,JK)=ZBUF(IPOS+11)
              IPOS=IPOS+11
            ENDDO
          ENDDO
          DO JN=1,6
            DO JK=1,KLEV
              DO JL=IBEG,IEND
                PSAER (JL,JN,JK)=ZBUF(IPOS+1)
                IPOS=IPOS+1
              ENDDO
            ENDDO
          ENDDO
          DO JK=1,KLEV+1
            DO JL=IBEG,IEND
              PSHPR (JL,JK)=ZBUF(IPOS+1)
              PSHTI (JL,JK)=ZBUF(IPOS+2)
              PSTRSO(JL,JK)=ZBUF(IPOS+3)
              PSLWFC(JL,JK)=ZBUF(IPOS+4)
              PSSWFC(JL,JK)=ZBUF(IPOS+5)
              PSFRTH(JL,JK)=ZBUF(IPOS+6)
              PSFRSO(JL,JK)=ZBUF(IPOS+7)
              IPOS=IPOS+7
            ENDDO
          ENDDO
          IF( IPOS /= ILRECV )THEN
            WRITE(NULOUT,'(" RADCLB AT 280, ERROR IN RCV, IPOS=",&
             & I6," ILRECV=",I6)') IPOS,ILRECV  
            CALL ABOR1(' **RADCLB** AT 280, ERROR IN RCV')
          ENDIF
        ENDIF
      ENDDO
    ENDIF

! Perform barrier synchronisation to guarantee all processors have
! completed communication

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='RADCLB(L):')
    ENDIF

  ENDDO

ELSE

! ********************
! * WE ARE RESTORING *
! ********************

! LOOP OVER NUMBER OF MAILBOX SAFE SIZED CHUNKS

  IRLONIS=NRIMAXT+1
  IRLONIR=NRIMAXLT+1

  DO JCHUNK=1,NRLRCHUNKS

! ARE WE A SENDER

    IF( NRIMAXT < NRIMAXLT )THEN
      DO JJP=1,NRLPRCS
        IPOINTS=MIN(NRLRPOINTS,NRIMAXLN(JJP)-(JCHUNK-1)*NRLRPOINTS)
        IPOINTS=MAX(0,IPOINTS)
        IF( IPOINTS > 0 )THEN
          IPOS=0
          IBEG=IRLONIS+ILBOFF(JJP)+(JCHUNK-1)*NRLRPOINTS
          IEND=IBEG+IPOINTS-1
          DO JL=IBEG,IEND
            ZBUF(IPOS+1)=PSMU0 (JL)
            ZBUF(IPOS+2)=PSFRSOD(JL)
            ZBUF(IPOS+3)=PSEMIT(JL)
            ZBUF(IPOS+4)=PSSUDU(JL)
            ZBUF(IPOS+5)=PSUVDF(JL)
            ZBUF(IPOS+6)=PSPARF(JL)
            ZBUF(IPOS+7)=PSPARCF(JL)
            ZBUF(IPOS+8)=PSTINCF(JL)
            ZBUF(IPOS+9)=PSBAS (JL)
            ZBUF(IPOS+10)=PSTOP (JL)
            IPOS=IPOS+10
          ENDDO
    
          DO JK=1,KLEV+1
            DO JL=IBEG,IEND
              ZBUF(IPOS+1)=PSLWFC(JL,JK)
              ZBUF(IPOS+2)=PSSWFC(JL,JK)
              ZBUF(IPOS+3)=PSFRTH(JL,JK)
              ZBUF(IPOS+4)=PSFRSO(JL,JK)
              IPOS=IPOS+4
            ENDDO
          ENDDO
          IF( IPOS > IBUFLEN )THEN
            WRITE(NULOUT,'(" RADCLB At 380 IPOS > IBUFLEN,IPOS=",&
             & I6," IBUFLEN=",I6)') IPOS,IBUFLEN  
            CALL ABOR1(' **RADCLB** At 380 IPOS > IBUFLEN')
          ENDIF
          ITAG=mtagrclb+2
          CALL GSTATS(614,0)
          CALL SET2PE(ISEND,NRIMAXLA(JJP),NRIMAXLB(JJP),0,0)
          CALL MPL_SEND(ZBUF(1:IPOS),KDEST=NPRCIDS(ISEND),KTAG=ITAG, &
           & CDSTRING='RADCLB(R):')  
          CALL GSTATS(614,1)
        ENDIF
      ENDDO
    ENDIF

! ARE WE A RECEIVER

    IF( NRIMAXT > NRIMAXLT )THEN
      DO JJP=1,NRLPRCS
        IPOINTS=MIN(NRLRPOINTS,NRIMAXLN(JJP)-(JCHUNK-1)*NRLRPOINTS)
        IPOINTS=MAX(0,IPOINTS)
        IF( IPOINTS > 0 )THEN
          ITAG=mtagrclb+2
          CALL GSTATS(614,0)
          CALL SET2PE(IRECV,NRIMAXLA(JJP),NRIMAXLB(JJP),0,0)
          ILEN=IPOINTS*NRLRDATA
          CALL MPL_RECV(ZBUF(1:ILEN),KSOURCE=NPRCIDS(IRECV),KTAG=ITAG, &
           & KOUNT=ILRECV,KFROM=IRCVID,KRECVTAG=IRCVTG,CDSTRING='RADCLB(R):')  
          CALL GSTATS(614,1)
          IF( ILRECV == 0.OR.IRCVID /= nprcids(IRECV) .OR.IRCVTG /= ITAG )THEN
            WRITE(NULOUT,'(" RADCLB AT 400, ERROR IN RCV, ILRECV="&
             & ,I6," IRCVID=",I6," IRCVTG=",I6)')  
            CALL ABOR1(' **RADCLB** AT 400, ERROR IN RCV')
          ENDIF
          IPOS=0
          IBEG=IRLONIR+ILBOFF(JJP)+(JCHUNK-1)*NRLRPOINTS
          IEND=IBEG+IPOINTS-1
          DO JL=IBEG,IEND
            PSMU0 (JL) =ZBUF(IPOS+1)
            PSFRSOD(JL)=ZBUF(IPOS+2)
            PSEMIT (JL)=ZBUF(IPOS+3)
            PSSUDU (JL)=ZBUF(IPOS+4)
            PSUVDF (JL)=ZBUF(IPOS+5)
            PSPARF (JL)=ZBUF(IPOS+6)
            PSPARCF(JL)=ZBUF(IPOS+7)
            PSTINCF(JL)=ZBUF(IPOS+8)
            PSBAS  (JL)=ZBUF(IPOS+9)
            PSTOP  (JL)=ZBUF(IPOS+10)
            IPOS=IPOS+10
          ENDDO
    
          DO JK=1,KLEV+1
            DO JL=IBEG,IEND
              PSLWFC(JL,JK)=ZBUF(IPOS+1)
              PSSWFC(JL,JK)=ZBUF(IPOS+2)
              PSFRTH(JL,JK)=ZBUF(IPOS+3)
              PSFRSO(JL,JK)=ZBUF(IPOS+4)
              IPOS=IPOS+4
            ENDDO
          ENDDO
          IF( IPOS /= ILRECV )THEN
            WRITE(NULOUT,'(" RADCLB AT 480, ERROR IN RCV, IPOS=",&
             & I6," ILRECV=",I6)') IPOS,ILRECV  
            CALL ABOR1(' **RADCLB** AT 480, ERROR IN RCV')
          ENDIF
        ENDIF
      ENDDO
    ENDIF
  
! Perform barrier synchronisation to guarantee all processors have
! completed communication

    IF( NPROC > 1 )THEN
      CALL MPL_BARRIER(CDSTRING='RADCLB(R):')
    ENDIF

  ENDDO

ENDIF

DEALLOCATE(ZBUF)

IF (LHOOK) CALL DR_HOOK('RADCLB',1,ZHOOK_HANDLE)
END SUBROUTINE RADCLB
