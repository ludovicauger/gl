SUBROUTINE EWRLSGRAD

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMLUN   ,ONLY : NULOUT   ,NULUSR3
USE YOMDIM   ,ONLY : NDGLG    ,NDGLL    ,NDGSAL   ,NDGENL   ,&
 & NDLON   ,NFLEVG   ,&
 & NFPASS  ,LSPT       
USE YEMDIM   ,ONLY : NG3D3    ,NG2D3
USE YOMCT0   ,ONLY : CNMEXP   ,NPROC    ,NPRGPNS  ,NPRGPEW  ,&
 & LRUBC   ,LOUTPUT  ,LNHDYN   ,NPRINTLEV  
USE YOMCT3   ,ONLY : NSTEP
USE YOMDYN   ,ONLY : TSTEP
USE YOMOP    ,ONLY : CNMCA    ,LINC
USE YOMRIP   ,ONLY : NINDAT   ,NSSSSS
USE YEMCT0   ,ONLY : LQCPL    ,NECRIPL
USE YOMMP    ,ONLY : LSPLIT   ,MYPROC   ,NFRSTLAT
USE YOMTAG   ,ONLY : MTAGDISTGP
USE MPL_MODULE
USE YOM_YGFL,ONLY : YQ, YL, YI
USE YEMDYN   , ONLY : NDIMCPL
USE YOMGMV   , ONLY :  YT0

#ifdef DOC

!**** *EWRLSGRAD* Writes the large scale coupling data from gt3buf
!                into an FA-file

!     Purpose.
!     --------
!     Save the adjoint with respect to the large scale gridpoint coupling
!     into an FA-file (== gradient to LBC)
!     The routine is shaped in such a way that it should work both in
!     shared and distributed memory environment (but DM not yet tested...)

!**   Interface.
!     ----------
!        *CALL* *EWRLSGRAD*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Too many

!     Method.
!     -------
!     The "all in one" technique is favoured: everything is done inside
!     ewrlsgrad:
!     a.- copy the local adjoint coupling data from the buffer to a local
!         array (contains E+I zone only) via esc2r
!     b.- open the gradient FA-file
!     c.- if more than 1 proc are used, those which are not iomaster send
!         their data immediatly
!     d.- the iomaster waits for receiving all the messages (if any),
!         and copies its own data to the final gridpoint array zreelg
!     e.- the fields are written in the file, field by field and level
!         by level (horizontal gridpoint fields)

!     For sure, the technical choices are far from optimum as far as
!     distributed input/ouput are concerned, because only one and sole
!     processor is writing after recollecting every thing from the others.
!     But it should be kept in mind that this routine only is called by
!     configuration 801 and is not devoted to operations.

!     Externals.
!     ----------
!       MPL_SEND,MPL_RECV,MPL_PROBE,FAITOU,FANDAR,FAISAN,FAIRME
!       SC2CGAP,ESC2R

!     Reference.
!     ----------
!       None

!     Author.
!     -------
!       Claude Fischer    * CNRM/GMAP *

!     Modifications.
!     --------------
!        Original : 99-03-15
!        Claude Fischer 99-08-02  modified esc2r (according ryad)
!        C. Soci        00-04-05  time managing of writing lsg file
!        C. Fischer     01-03-15  new MPL message passing
!        P. Smolikova   02-09-30  interface to SC2CGAP for d4 in NH
!        A. Bogatchev   03-10-06  remove LSPQ,LSPL,LSPI, introducing GFL structure instead
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        R.ZAABOUL     08-Dec-2003 Introduction of ZGT3GMV, ZGT3GMVS and ZGT3GFL
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL(KIND=JPRB) :: ZGT3GMV(NDLON,NFLEVG,YT0%NDIM)
REAL(KIND=JPRB) :: ZGT3GMVS(NDLON,YT0%NDIMS)
REAL(KIND=JPRB) :: ZGT3GFL(NDLON,NFLEVG,NDIMCPL)
REAL(KIND=JPRB),ALLOCATABLE:: ZBUFT3(:)
REAL(KIND=JPRB),ALLOCATABLE:: ZBUFR(:)
REAL(KIND=JPRB),ALLOCATABLE:: ZREELG(:,:)
REAL(KIND=JPRB),ALLOCATABLE:: ZREELV(:)

INTEGER(KIND=JPIM) :: IDATEF(11)

CHARACTER :: CLFNAM*16,CLF1*3,CLF2*4,CLF3*5,CLINC*4
CHARACTER :: CLLEV*4
CHARACTER (LEN = 12) ::  CLFIELD(NG3D3+NG2D3)

INTEGER(KIND=JPIM) :: IAT3, IDGLL, IDIM2D, IDIM3D, IDIM_BUFR, IDIM_BUFT3,&
 & IEVT3, IFIELDOFF, IFIELDS, IFLD, IFLDSFLT, &
 & IFSTLAT, IFSTLATOFF, IGGP, IGP, IGPTOTH, &
 & IHVT3, IHVT3L, IHVT3M, IIT3, IIT3L, IIT3M, &
 & ILENMES, ILENR, ILT3, ILT3L, ILT3M, &
 & INBARI, INBARP, INIMES, INUL, INUML, IO3T3, &
 & IO3T3L, IO3T3M, IOFFSET, IOMASTER, &
 & IQT3, IQT3L, IQT3M, IREP, ISENDER, ISPD3, &
 & ISPD3L, ISPD3M, ISPT3, ISPT3L, ISPT3M, ISVD3, &
 & ISVD3L, ISVD3M, ISVT3, ISVT3L, ISVT3M, ITAG, &
 & ITIMLEV, ITRUE_FIELDS, ITT3, ITT3L, &
 & ITT3M, IUT3, IUT3L, IVIDT3, IVORT3, IVT3, &
 & IVT3L, JFLD, JGL, JLEV, JLON, JPROC, I_KINC, IINC  

LOGICAL :: LLDER, LLSPEC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "esc2r.intfb.h"

!-------------------------------------------------------------------
!*   1. START UP
!    1.1 Initialize and test message passing options

IF (LHOOK) CALL DR_HOOK('EWRLSGRAD',0,ZHOOK_HANDLE)
WRITE(NULOUT,*) ' *** EWRLSGRAD *** '

IOMASTER=1
INUML=0
IF (NPRGPEW > 1) THEN
  WRITE(NULOUT,*) ' EWRLSGRAD: ERROR THIS ROUTINE DOES NOT ',&
   & 'ALLOW NPRGPEW STRICTLY BIGGER THAN 1'  
  CALL ABOR1('EWRLSGRAD: ABORT CALLED')
ENDIF
IF (LSPLIT) THEN
  WRITE(NULOUT,*) ' EWRLSGRAD: ERROR THIS ROUTINE DOES NOT ',&
   & 'ALLOW LSPLIT TO BE TRUE (FIXED NDLON IS REQUIRED)'  
  CALL ABOR1('EWRLSGRAD: ABORT CALLED')
ENDIF

!    1.2 Initialize and test grid point options

IF (LRUBC.OR.LQCPL) THEN
  WRITE(NULOUT,*) ' EWRLSGRAD: LRUBC AND LQCPL ARE FORBIDDEN'
  CALL ABOR1('EWRLSGRAD: ABORT CALLED')
ENDIF
IF (NECRIPL /= 1) THEN
  WRITE(NULOUT,*) ' EWRLSGRAD: NECRIPL MUST BE EQUAL TO 1'
  CALL ABOR1('EWRLSGRAD: ABORT CALLED')
ENDIF
IF (YL%LSP.OR.YI%LSP) THEN
  WRITE(NULOUT,*) ' EWRLSGRAD: NO LIQUID OR ICE WATER WILL BE ',&
   & 'WRITTEN IN COUPLING GRADIENT FILE'  
ENDIF
IF (NFPASS > 0) THEN
  WRITE(NULOUT,*) ' EWRLSGRAD: NO PASSIVE TRACER  WILL BE ',&
   & 'WRITTEN IN COUPLING GRADIENT FILE'  
ENDIF

IFIELDS=NG3D3*NFLEVG+NG2D3
IOFFSET=0
IDIM3D=0
IDIM2D=0

ZGT3GMV=0.0_JPRB
ZGT3GMVS=0.0_JPRB
ZGT3GFL=0.0_JPRB

CLFIELD(:)='LSCGRAD_UNKN'

IOFFSET=IOFFSET+1
CLFIELD(IOFFSET)='LSCGRAD_UUUU'
IOFFSET=IOFFSET+1
CLFIELD(IOFFSET)='LSCGRAD_VVVV'
IF (LSPT) THEN
  IOFFSET=IOFFSET+1
  CLFIELD(IOFFSET)='LSCGRAD_TEMP'
ENDIF
IF ( YQ%LSP ) THEN
  IOFFSET=IOFFSET+1
  CLFIELD(IOFFSET)='LSCGRAD_HUMQ'
ENDIF
IF (LNHDYN) THEN
  IOFFSET=IOFFSET+1
  CLFIELD(IOFFSET)='LSCGRAD_PDEP'
  IOFFSET=IOFFSET+1
  CLFIELD(IOFFSET)='LSCGRAD_VDIV'
ENDIF
IDIM3D=IOFFSET
IOFFSET=IOFFSET+1
CLFIELD(IOFFSET)='LSCGRAD_SURP'
IDIM2D=IOFFSET-IDIM3D

!cf  itrue_fields is transcendental to all procs (same everywhere)
!    to be specific:
!      - ifields is the total number of fields in gt3buf (including derivatives)
!      - itrue_fields is the true number of fields which are coupled for
!        necripl=1 (basically, u,v,T,q,phat,dhat,surf pressure)
!    thus, the computation of itrue_fields follows closely the tests
!    done in elscot1 for the relaxation

ITRUE_FIELDS=IDIM3D*NFLEVG+IDIM2D
IOFFSET=0

IF (NPRINTLEV >= 1) THEN
  WRITE(NULOUT,*) ' Total number of fields in GT3BUF : ',&
   & IFIELDS,' Number of coupled fields : ',ITRUE_FIELDS  
  WRITE(NULOUT,*) ' Split into 3D fields (total)     : ',&
   & NG3D3  ,' (really coupled)         : ',IDIM3D  
  WRITE(NULOUT,*) ' Split into 2D fields (total)     : ',&
   & NG2D3  ,' (really coupled)         : ',IDIM2D  
ENDIF

!*   2. COPY THE PROCESSOR LOCAL LBC-COUPLING BUFFER
!    2.1 Compute addresses in gt3buf

LLDER=.TRUE.
CALL SC2CGAP(IVORT3,IVIDT3,IUT3,IVT3,IUT3L,IVT3L,&
 & IHVT3,ITT3,IQT3,IO3T3,ILT3,IIT3,ISPD3,ISVD3,IHVT3L,ITT3L,&
 & IQT3L,IO3T3L,ILT3L,IIT3L,ISPD3L,ISVD3L,IHVT3M,ITT3M,&
 & IQT3M,IO3T3M,ILT3M,IIT3M,ISPD3M,ISVD3M,ISVT3,ISVT3L,&
 & ISVT3M,ISPT3,ISPT3L,ISPT3M,IEVT3,IAT3,INUL,INUL,INUL,&
 & IFIELDS,IFLDSFLT,LLDER,.FALSE.,.FALSE.,1,NFLEVG,&
 & INUL,INUL,INUL,INUL)  

!    2.2 Read in gt3buf all the local rows of latitude
!         by the way, the buffer-type of organisation of arpege/aladin
!         is replaced by a horizontal staggering

IDIM_BUFT3=ITRUE_FIELDS*NDGLL*NDLON
ALLOCATE(ZBUFT3(IDIM_BUFT3))
ZBUFT3(:)=0.0_JPRB
ITIMLEV=1
DO JGL=NDGSAL,NDGENL
  IOFFSET=(JGL-NDGSAL)*NDLON

  CALL ESC2R(ITIMLEV,ZGT3GMV,ZGT3GMVS,ZGT3GFL,NDLON)
  DO JLEV=1,NFLEVG
    DO JLON=1,NDLON
      ZBUFT3(JLON+IOFFSET)=ZGT3GMV(JLON,JLEV,YT0%MU)
    ENDDO
    IOFFSET=IOFFSET+NDGLL*NDLON
  ENDDO
  DO JLEV=1,NFLEVG
    DO JLON=1,NDLON
      ZBUFT3(JLON+IOFFSET)=ZGT3GMV(JLON,JLEV,YT0%MV)
    ENDDO
    IOFFSET=IOFFSET+NDGLL*NDLON
  ENDDO
  IF (LSPT) THEN
    DO JLEV=1,NFLEVG
      DO JLON=1,NDLON
        ZBUFT3(JLON+IOFFSET)=ZGT3GMV(JLON,JLEV,YT0%MT)
      ENDDO
      IOFFSET=IOFFSET+NDGLL*NDLON
    ENDDO
  ENDIF
  IF (YQ%LSP) THEN
    DO JLEV=1,NFLEVG
      DO JLON=1,NDLON
        ZBUFT3(JLON+IOFFSET)=ZGT3GFL(JLON,JLEV,YQ%MPSP)
      ENDDO
      IOFFSET=IOFFSET+NDGLL*NDLON
    ENDDO
  ENDIF
  IF (LNHDYN) THEN
    DO JLEV=1,NFLEVG
      DO JLON=1,NDLON
        ZBUFT3(JLON+IOFFSET)=ZGT3GMV(JLON,JLEV,YT0%MSPD)
      ENDDO
      IOFFSET=IOFFSET+NDGLL*NDLON
    ENDDO
    DO JLEV=1,NFLEVG
      DO JLON=1,NDLON
        ZBUFT3(JLON+IOFFSET)=ZGT3GMV(JLON,JLEV,YT0%MSVD)
      ENDDO
      IOFFSET=IOFFSET+NDGLL*NDLON
    ENDDO
  ENDIF
!  IPTR=ISPT3
  DO JLON=1,NDLON
    ZBUFT3(JLON+IOFFSET)=ZGT3GMVS(JLON,YT0%MSP)
  ENDDO
ENDDO
IOFFSET=0

!*   3. COMMUNICATE THE COUPLING DATA BETWEEN PROCS AND WRITE TO FILE
!    3.1 Open gradient file

IF (MYPROC == IOMASTER) THEN
! Open the LS gradient file
  INIMES=1
  INBARP=IFIELDS
  INBARI=0
  CLF1='LSG'
  CLF2=CNMEXP(1:4)
  CLF3='GT3B+'
  IF(LINC) THEN
    I_KINC=NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
  ELSE
    I_KINC=NSTEP
    IF(NSTEP==1) I_KINC=0
  ENDIF
  WRITE(CLINC,'(I4.4)') I_KINC
  WRITE(CLFNAM,'(A3,A4,A5,A4)') CLF1,CLF2,CLF3,CLINC
  CALL FAITOU(IREP,NULUSR3,.TRUE.,CLFNAM,'UNKNOWN',&
   & .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)  
! Setup date
  IDATEF(1) = NINDAT/10000
  IDATEF(2) = (NINDAT-10000*IDATEF(1))/100
  IDATEF(3) = NINDAT-10000*IDATEF(1)-100*IDATEF(2)
  IDATEF(4) = NSSSSS/3600
  IDATEF(5) = 0
  IDATEF(6) = 1
  IINC=NINT(REAL(NSTEP,JPRB)*TSTEP/3600._JPRB)
  IDATEF(7) = IINC
  IDATEF(8) = 0
  IDATEF(9) = 10
  IF(NSTEP==1) IDATEF(9) = 1
  IDATEF(10)= 0
  IDATEF(11)= 0
  CALL FANDAR(IREP,NULUSR3,IDATEF)
ENDIF

!    3.2 Send data if more than 1 proc

INUML=INUML+1
ITAG=MTAGDISTGP+INUML*IOMASTER*NPROC+MYPROC
IF ((NPROC > 1).AND.(MYPROC /= IOMASTER)) THEN

  CALL MPL_SEND(ZBUFT3(1:IDIM_BUFT3),KDEST=IOMASTER,KTAG=ITAG, &
   & CDSTRING='EWRLSGRAD:')  

ENDIF

!    3.3 Receive data and copy to the gridpoint array of iomaster

IF (MYPROC == IOMASTER) THEN
! begin of test and work only if iomaster

  ALLOCATE(ZREELG(NDGLG*NDLON,ITRUE_FIELDS))
  ALLOCATE(ZREELV(NDGLG*NDLON))
  ZREELG(:,:)=0.0_JPRB
  ZREELV(:)=0.0_JPRB

  IF (NPROC > 1) THEN

    IDIM_BUFR=NDGLG*NDLON*ITRUE_FIELDS
    ALLOCATE(ZBUFR(IDIM_BUFR))
    ZBUFR(:)=0.0_JPRB

    DO JPROC=1,NPRGPNS
      WRITE(NULOUT,*)'JPROC= ',JPROC
      IF (JPROC /= IOMASTER) THEN
        ITAG=MTAGDISTGP+INUML*IOMASTER*NPROC+JPROC
        ILENMES=IDIM_BUFR
        CALL MPL_RECV(ZBUFR(1:ILENMES),KSOURCE=JPROC,KTAG=ITAG, &
         & KOUNT=ILENR,KFROM=ISENDER,CDSTRING='EWRLSGRAD:')  
        IDGLL=ILENR/(NDLON*ITRUE_FIELDS)

        IFSTLAT=NFRSTLAT(JPROC)
        IFSTLATOFF=(IFSTLAT-1)*NDLON

        DO JFLD=1,ITRUE_FIELDS
          DO JGL=1,IDGLL
            DO JLON=1,NDLON
              IGP=JLON+(JGL-1)*NDLON+IFSTLATOFF
              IGGP=JLON+(JGL-1)*NDLON+(JFLD-1)*NDLON*IDGLL
              ZREELG(IGP,JFLD)=ZBUFR(IGGP)
            ENDDO
          ENDDO
        ENDDO

      ENDIF
    ENDDO

    DEALLOCATE(ZBUFR)

  ENDIF

  DO JFLD=1,ITRUE_FIELDS
    DO JGL=1,NDGLL
      DO JLON=1,NDLON
        IGP=JLON+(JGL-1)*NDLON
        IGGP=JLON+(JGL-1)*NDLON+(JFLD-1)*NDLON*NDGLL
        ZREELG(IGP,JFLD)=ZBUFT3(IGGP)
      ENDDO
    ENDDO
  ENDDO

!    3.4 Write the LS data into FA-file

  IGPTOTH=NDGLG*NDLON
  IFIELDOFF=0
  LLSPEC=.FALSE.

  DO JFLD=1,IDIM3D
    DO JLEV=1,NFLEVG
      WRITE(CLLEV,'(A1,I3.3)') 'S',JLEV
      IFLD=JLEV+(JFLD-1)*NFLEVG
      ZREELV(1:IGPTOTH)=ZREELG(1:IGPTOTH,IFLD)
      CALL FAIENC(IREP,NULUSR3,CLLEV,JLEV,CLFIELD(JFLD),ZREELV,LLSPEC)
      IF (LOUTPUT)&
       & WRITE(NULOUT,'(2X,A,I3.3,'' WRITTEN TO ALADIN FILE '')')&
       & CLFIELD(JFLD),JLEV  
    ENDDO
  ENDDO
  IFIELDOFF=IFIELDOFF+NFLEVG*IDIM3D
  DO JFLD=1,IDIM2D
    CLLEV='SURF'
    ZREELV(1:IGPTOTH)=ZREELG(1:IGPTOTH,JFLD+IFIELDOFF)
    CALL FAIENC(IREP,NULUSR3,CLLEV,1,CLFIELD(JFLD+IDIM3D),ZREELV,LLSPEC)
    IF (LOUTPUT)&
     & WRITE(NULOUT,'(2X,A,'' WRITTEN TO ALADIN FILE '')')&
     & CLFIELD(JFLD+IDIM3D)  
  ENDDO

!    3.5 Close the gradient file

  CALL FAIRME(IREP,NULUSR3,'UNKNOWN')

  DEALLOCATE(ZREELG)
  DEALLOCATE(ZREELV)

! end of test on iomaster
ENDIF

DEALLOCATE(ZBUFT3)

!-------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('EWRLSGRAD',1,ZHOOK_HANDLE)
END SUBROUTINE EWRLSGRAD
