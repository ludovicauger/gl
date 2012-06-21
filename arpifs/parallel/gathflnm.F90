SUBROUTINE GATHFLNM(KIND,KTAG,KNFL,KDOM,CDNOMA,KNOMA,KVALCO,&
                    &KLONGA,KMASK,KDIM,KAVE,KMIN,KMAX,LDNORM,KPTR)


!**** *GATHFLNM*  Communicate arrays of packed fields, Arpege fields names and norms 

!     Purpose.
!     --------

!**   Interface.
!     ----------
!        *CALL* *GATHFLNM(KTAG,KNFL,KDOM,CDNOMA,KNOMA,KVALCO,KLONGA,KDIM,
!                         KAVE,KMIN,KMAX,LDNORM)

!        Explicit arguments :
!        --------------------
!         KIND   : 0 <=> SEND ; 1 <=> RECV
!         KTAG   : message tag
!         KNFL   : number of fields
!         KDOM   : number of subdomains
!         CDNOMA : name of the fields
!         KNOMA  : effective length of CDNOMA
!         KVALCO : packed fields
!         KLONGA : effective length (in REAL 64 bits) of KVALCO for each subdomain
!         KMASK  : binary mask ; =0 to skip the field (no write out) ; else =1
!         KDIM   : Declared dimension of KVALCO in calling routine
!         KAVE   : mean of field
!         KMIN   : min of field
!         KMAX   : max of field
!         LDNORM : .TRUE. to communicate norms
!         KPTR   : subdomains first point adress

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!       All data is collected in a single message as an integer array.

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        MPP Group Meteo-France

!     Modifications.
!     --------------
!        Original: 98-02-19
!        Optimized : 98-06  : Only one message sent or received,      
!                             Introduce scatmsg and gathmsg
!                             Add norms parameters to message (8 integers)
!        Modified : 98-12-30 R. El Khatib several fields at once + simplifications
!    R. El Khatib : 99-12-27 KPTR necessary if more than 1 subdomain
!     ---------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMTAG   , ONLY : MTAGPART
USE YOMMPI   , ONLY : MINTET


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN)    :: KDIM, KIND, KTAG, KNFL, KDOM
INTEGER_M, INTENT(IN)    :: KPTR(KDOM)
LOGICAL,   INTENT(IN)    :: LDNORM
CHARACTER(LEN=16), INTENT(INOUT) :: CDNOMA(KNFL,KDOM)
INTEGER_M, INTENT(INOUT) :: KVALCO(2*KDIM,KNFL), KAVE(2,KNFL,KDOM)
INTEGER_M, INTENT(INOUT) :: KMIN(2,KNFL,KDOM), KMAX(2,KNFL,KDOM)
INTEGER_M, INTENT(INOUT) :: KLONGA(KNFL,KDOM), KMASK(KNFL,KDOM)
INTEGER_M, INTENT(INOUT) :: KNOMA(KNFL,KDOM)

!     IMESS   : message to send or recieve
!     ILEN    : message lenth
!     ILENMAX : max. message lenth

INTEGER_M, ALLOCATABLE :: IMESS(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IERR, ILEN, ILENMAX, ILONGA, ILONGNOM, INOMAX, INORM, IMASK, &
             &ISENDR, ITAG, ITAGR, IWORD, JCHAR, JDOM, JFLD, JW, ILENFLD

INTEGER_M :: IOFF(KDOM)

!     ------------------------------------------------------------------

!*     1. PREPARATIONS
!         ------------

! Count the maximum number of words :
IMASK=1
ILONGNOM=1
INOMAX=16
INORM=6
ILONGA=1
ILENFLD=2*KDIM
ILENMAX = KNFL*KDOM*(IMASK+ILONGNOM+INOMAX+INORM+ILONGA+ILENFLD)
ALLOCATE(IMESS(ILENMAX))
ITAG=MTAGPART+KTAG
! Offset to current subdomain in KVALCO : 
DO JDOM=1,KDOM
  IOFF(JDOM)=(KPTR(JDOM)-1)*2
ENDDO

!*     2. CONCATENATE & SEND, OR RECIEVE & SPLIT
!         --------------------------------------

IF (KIND == 0) THEN

  IMESS(:)=0
  IWORD=0

  DO JFLD=1,KNFL
    DO JDOM=1,KDOM

!     Write mask
      IMESS(IWORD+1) = KMASK (JFLD,JDOM)
      IWORD=IWORD+1
      
      IF (KMASK (JFLD,JDOM) == 1) THEN
!       write field name length
        IMESS(IWORD+1) = KNOMA(JFLD,JDOM)
        IWORD=IWORD+1
!       write field name 
        DO JCHAR=1,KNOMA(JFLD,JDOM)
          IMESS(IWORD+JCHAR)=ICHAR(CDNOMA(JFLD,JDOM)(JCHAR:JCHAR))
        ENDDO
        IWORD=IWORD+KNOMA(JFLD,JDOM)
!       write norms        
        IF (LDNORM) THEN
          IMESS(IWORD+1) = KAVE(1,JFLD,JDOM)
          IMESS(IWORD+2) = KAVE(2,JFLD,JDOM)
          IMESS(IWORD+3) = KMIN(1,JFLD,JDOM)
          IMESS(IWORD+4) = KMIN(2,JFLD,JDOM)
          IMESS(IWORD+5) = KMAX(1,JFLD,JDOM)
          IMESS(IWORD+6) = KMAX(2,JFLD,JDOM)
          IWORD=IWORD+6
        ENDIF
!       write field length
        IMESS(IWORD+1) = KLONGA(JFLD,JDOM)
        IWORD=IWORD+1
!       write field        
        DO JW=1,2*KLONGA(JFLD,JDOM)
          IMESS(IWORD+JW) = KVALCO(IOFF(JDOM)+JW,JFLD)
        ENDDO
        IWORD=IWORD+(2*KLONGA(JFLD,JDOM))
      ENDIF

    ENDDO
  ENDDO

  ILEN = IWORD

  CALL MPE_SEND(IMESS,ILEN,MINTET,1,ITAG,0,0,0,IERR)
  IF (IERR < 0) THEN
    CALL ABOR1(' GATHFLNM : ERROR IN MPE_SEND')
  ENDIF

ELSE

  CALL MPE_RECV(IMESS,ILENMAX,MINTET,-1,ITAG,0,0,0,ILEN,ISENDR,ITAGR,IERR)
  IF (IERR < 0) THEN
    CALL ABOR1(' GATHFLNM : ERROR IN MPE_RECV')
  ENDIF
  IF (ILENMAX < ILEN) THEN
    CALL ABOR1(' GATHFLNM : MESSAGE RECIEVED TOO BIG')
  ENDIF

  IWORD=0

  DO JFLD=1,KNFL
    DO JDOM=1,KDOM

!     Read mask
      KMASK (JFLD,JDOM) = IMESS(IWORD+1)
      IWORD=IWORD+1

      IF (KMASK (JFLD,JDOM) == 1) THEN
!       Read field name lenght
        KNOMA(JFLD,JDOM) = IMESS(IWORD+1)
        IWORD=IWORD+1
!       Read field name
        DO JCHAR=1,KNOMA(JFLD,JDOM)
          CDNOMA(JFLD,JDOM)(JCHAR:JCHAR) = CHAR(IMESS(IWORD+JCHAR))
        ENDDO
        IWORD=IWORD+KNOMA(JFLD,JDOM)
!       Read norms
        IF (LDNORM) THEN
          KAVE(1,JFLD,JDOM) = IMESS(IWORD+1)
          KAVE(2,JFLD,JDOM) = IMESS(IWORD+2)
          KMIN(1,JFLD,JDOM) = IMESS(IWORD+3)
          KMIN(2,JFLD,JDOM) = IMESS(IWORD+4)
          KMAX(1,JFLD,JDOM) = IMESS(IWORD+5)
          KMAX(2,JFLD,JDOM) = IMESS(IWORD+6)
          IWORD=IWORD+6
        ENDIF
!       Read field length
        KLONGA(JFLD,JDOM) = IMESS(IWORD+1)
        IWORD=IWORD+1
!       Read field 
        DO JW=1,2*KLONGA(JFLD,JDOM)
          KVALCO(IOFF(JDOM)+JW,JFLD) = IMESS(IWORD+JW)
        ENDDO
        IWORD=IWORD+(2*KLONGA(JFLD,JDOM))
      ENDIF 

    ENDDO
  ENDDO

  IF (IWORD /= ILEN) THEN
    CALL ABOR1('GATHFLNM : MESSAGE RECIEVED WITH WRONG LENGTH')
  ENDIF
  
ENDIF

DEALLOCATE(IMESS)

!     ------------------------------------------------------------------
RETURN
END SUBROUTINE GATHFLNM
