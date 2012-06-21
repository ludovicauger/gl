      MODULE YOMPPDY

      USE PARDIM

      IMPLICIT NONE
      SAVE

!-------------------------------------------------------------------

!*     ARRAYS AND CONTROL FOR MODERN DYNAMICAL MET. POST-PROCESSING

!     THIS POST-PROCESSING IS ACTIVE IF LMDYPP IN /YOMCT0/ IS TRUE

!     LWPDYPP  : .T. when fields are to be written in WRPLPP
!     LWPDYTR  : .T. when fields are to be written in WRTRA
!     LWPDYDI  : .T. when some diagnostic print out is done in IOPACK
!     LROUVDY  : .T. if wind fields and vectors have to be rotated

!     NCOMPDY  : 0 if fields have not been computed
!     NDYLSTP  : last NSTEP when fields were computed

!     CLISPDY*20(JPFPPYX)  PERMANENT LIST OF FIELDS MEANT AS INTERNAL
!                         DOCUMENTATION AND FOR WRITING FILES
!                         SEE SUPP FOR INITIALIZATION AND PRINTOUT

!     NPDYRQ(NFPPYE)      FIELDS REQUIRED FOR THE CURRENT RUN
!                         FIELDS IN THIS POST-PROCESSING ARE
!                                       4NN
!                         WITH 1 <= NN <= NFPPYX
!                         NPDYRQ CONTAINS NON TRIVIAL NN FROM 1 TO
!                          NFPPYU

!     NFPPYU              ACTUAL NUMBER OF FIELDS REQUIRED BY USER

!     XPPMDY(0:NDLSM,NFPPYE,NDGSA:NDGEN) :
!                         GLOBAL ARRAY RECEIVING FIELDS COMPUTED IN POS
!                         AND OUTPUT TO FILE IN IOPACK

!     NOTE THAT BECAUSE SUPP IS CALLED AFTER SUALLO, THE ACTUAL SIZE
!     OF XPPMDY CANNOT BE ADJUSTED TO USER'S REQUIREMENTS. HOWEVER,
!     THE REST OF THE CODE ASSUMES IT IS.


      CHARACTER*20 CILIPDY(JPFPPYX) 

!      INTEGER NPDYRQ(NFPPYE)

      INTEGER NFPPYU 
      INTEGER NCOMPDY 
      INTEGER NDYLSTP 
      LOGICAL LWPDYPP 
      LOGICAL LWPDYTR 
      LOGICAL LWPDYDI 
      LOGICAL LROUVDY 

!     ARRAY CONTAINING FIELDS

!      REAL XPPMDY(0:NDLSM,NFPPYE,NDGSA:NDGEN)

!     WARNING : IF LMDYPP = FALSE, ARRAY XPPMDY HAS AN ACTUAL LENGTH
!     OF 1

!      OF POINTERS

!       /POMPPDY/ MPDYRQ, MPPMDY

!     POINTERS STATEMENTS
!      POINTER (MPDYRQ,NPDYRQ)
!      POINTER (MPPMDY,XPPMDY)

!--------------------------------------------------------------------
      END MODULE YOMPPDY
