MODULE YOMIOD

USE PARKIND1  ,ONLY : JPIM     ,JPRB

USE PARIOD


IMPLICIT NONE


!*     YOMIOD - I/O DEVICE NUMBERS                                        

!          D. VASILJEVIC   ECMWF     19/9/94                                    


!     NAME           TYPE             MEANING                                   
!     ----           ----             -------                                   
!     LBUFERIO        L     BUFFER IN/OUT SWITCH
!     LIEEEIN         L     INPUT IEEE CONVERSION
!     LIEEEOUT        L     OUTPUT IEEE CONVERSION
!     LOCMASIN        L     OUTPUT CMA REPS. TO BE WRITTEN ONE BY ONE
!     LOBUFSIN        L     OUTPUT BUFR REPS. TO BE WRITTEN ONE BY ONE
!     lnewcmaio       L     Use the CMA I/O-library
!     lnewbufrio      L     Use the BUFR I/O-library (not available yet)
!     lsyncwrite      L     Synchronize large block CMA & BUFR I/O-write between PEs
!     lsyncread       L     Synchronize large block CMA & BUFR I/O-read between PEs
!     nsynclim        I     Synchronize I/O if block size > nsynclim
!     NIN             I     $INPUT                                              
!     NOUT            I     $OUTPUT                                             
!     NAMLIS          I     NAMELIST                                           
!     NSTDERR         I     STANDARD ERROR
!     NCONVIO         I     INPUT/OUTPUT CONVENTIONAL OBS. BUFR FILE
!     NTOVSIO         I     INPUT/OUTPUT TOVS OBS. BUFR FILE
!     NATOVIO         I     INPUT/OUTPUT ATOVS OBS. BUFR FILE
!     NSCATIO         I     INPUT/OUTPUT SCAT OBS. BUFR FILE
!     NSSMIIO         I     INPUT/OUTPUT SSMI/TRMM OBS. BUFR FILE
!     NGEOSIO         I     INPUT/OUTPUT GEOS OBS. BUFR FILE
!     NREO3IO         I     INPUT/OUTPUT RETRIEVED OZONE LAYERS OBS. BUFR FILE
!     NA1BUIO         I     INPUT/OUTPUT AUX. (1) BUFR OBS. FILE
!     NA2BUIO         I     INPUT/OUTPUT AUX. (2) BUFR OBS. FILE
!     NSIMUIO         I     INPUT SIMULATED OBS. FILE
!     NOCMAIO         I     INPUT OLD CMA OBS. FILE
!     NCMAIO          I     INPUT/OUTPUT CMA FILES
!     NACMAO          I     OUTPUT AUX. CMA FILE
!     NFBBOI          I     FEEDBACK BUFR FILES
!     NTEMPBF         I     TEMPORARY BUFR FILES
!     NBUGDE          I     BUFR DECODING DEBUG FILE
!     NBUGEN          I     BUFR ENCODING DEBUG FILE
!     NBUGRE          I     BUFR DECODING DEBUG FILE (FOR RANGE)
!     NSCASPE         I     SCAT. SPEED BIAS CORRECTION
!     NSCASIG         I     SCAT. SIGMA0 BIAS CORRECTION
!     NSCATAB         I     SCAT. SIGMA0 TABLE
!     NSPECIO         I     SPECTRAL FILE
!     NIORQTYP()      I     LOCAL CODES FOR I/O REQUESTS:
!                            NIORQTYP( 1)=11 ; OPEN FOR READ
!                            NIORQTYP( 2)=12 ; OPEN FOR WRITE
!                            NIORQTYP( 3)=13 ; OPEN OLD FILE
!                            NIORQTYP( 4)=14 ; OPEN NEW FILE
!                            NIORQTYP( 5)=15 ; OPEN OLD FORMATED FILE
!                            NIORQTYP( 6)=15 ; OPEN NEW FORMATED FILE
!                            NIORQTYP( 7)= 0 ; RESERVED
!                            NIORQTYP( 8)= 0 ; RESERVED
!                            NIORQTYP( 9)= 0 ; RESERVED
!                            NIORQTYP(10)= 0 ; RESERVED

!                            NIORQTYP(11)=21 ; READ BUFR TYPE FILE
!                            NIORQTYP(12)=22 ; READ CMA TYPE FILE
!                            NIORQTYP(13)=23 ; READ NAMELIST TYPE FILE
!                            NIORQTYP(14)=24 ; READ ORDINARY FILE
!                            NIORQTYP(15)= 0 ; RESERVED
!                            NIORQTYP(16)= 0 ; RESERVED
!                            NIORQTYP(17)= 0 ; RESERVED
!                            NIORQTYP(18)= 0 ; RESERVED
!                            NIORQTYP(19)= 0 ; RESERVED
!                            NIORQTYP(20)= 0 ; RESERVED

!                            NIORQTYP(21)=31 ; WRITE BUFR TYPE FILE
!                            NIORQTYP(22)=32 ; WRITE CMA TYPE FILE
!                            NIORQTYP(23)=33 ; ORDINARY FILE
!                            NIORQTYP(24)= 0 ; RESERVED
!                            NIORQTYP(25)= 0 ; RESERVED
!                            NIORQTYP(26)= 0 ; RESERVED
!                            NIORQTYP(27)= 0 ; RESERVED
!                            NIORQTYP(28)= 0 ; RESERVED
!                            NIORQTYP(29)= 0 ; RESERVED
!                            NIORQTYP(30)= 0 ; RESERVED

!                            NIORQTYP(31)=41 ; CLOSE
!                            NIORQTYP(32)= 0 ; RESERVED
!                            NIORQTYP(33)= 0 ; RESERVED
!                            NIORQTYP(34)= 0 ; RESERVED
!                            NIORQTYP(35)= 0 ; RESERVED
!                            NIORQTYP(36)= 0 ; RESERVED
!                            NIORQTYP(37)= 0 ; RESERVED
!                            NIORQTYP(38)= 0 ; RESERVED
!                            NIORQTYP(39)= 0 ; RESERVED
!                            NIORQTYP(40)= 0 ; RESERVED

!                            NIORQTYP(41)=51 ; REWIND
!                            NIORQTYP(42)= 0 ; RESERVED
!                            NIORQTYP(43)= 0 ; RESERVED
!                            NIORQTYP(44)= 0 ; RESERVED
!                            NIORQTYP(45)= 0 ; RESERVED
!                            NIORQTYP(46)= 0 ; RESERVED
!                            NIORQTYP(47)= 0 ; RESERVED
!                            NIORQTYP(48)= 0 ; RESERVED
!                            NIORQTYP(49)= 0 ; RESERVED
!                            NIORQTYP(50)= 0 ; RESERVED

!     NFILETYP()      I     LOCAL CODES FOR FILE TYPES
!                            NFILETYP( 1)= 1 ; NAMELIST
!                            NFILETYP( 2)= 2 ; ORDINARY UNFORM. FORTRAN
!                            NFILETYP( 3)= 3 ; BUFR
!                            NFILETYP( 4)= 4 ; CMA
!                            NFILETYP( 5)= 5 ; NON ORD./BUFR/CMA
!                            NFILETYP( 6)= 6 ; ORDINARY FORM. FORTRAN
!                            NFILETYP( 7)= 0 ; RESERVED
!                            NFILETYP( 8)= 0 ; RESERVED
!                            NFILETYP( 9)= 0 ; RESERVED
!                            NFILETYP(10)= 0 ; RESERVED

LOGICAL LBUFERIO
LOGICAL LIEEEIN
LOGICAL LIEEEOUT
LOGICAL LOBUFSIN
LOGICAL LOCMASIN
logical lnewcmaio
logical lnewbufrio
logical lsyncwrite
logical lsyncread
INTEGER(KIND=JPIM) :: nsynclim
INTEGER(KIND=JPIM) :: NIN
INTEGER(KIND=JPIM) :: NOUT
INTEGER(KIND=JPIM) :: NAMLIS
INTEGER(KIND=JPIM) :: NSTDERR
INTEGER(KIND=JPIM) :: NCONVIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NTOVSIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NATOVIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NSCATIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NSSMIIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NGEOSIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NREO3IO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NA1BUIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NA2BUIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NSIMUIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NOCMAIO(JPMXBF6H)
INTEGER(KIND=JPIM) :: NCMAIO(JPMXCMAF)
INTEGER(KIND=JPIM) :: NACMAO(JPMXCMAF)
INTEGER(KIND=JPIM) :: NTEMPBF(JPMXBUFF)
INTEGER(KIND=JPIM) :: NFBBOI(JPMXBUFF)
INTEGER(KIND=JPIM) :: NBUGDE
INTEGER(KIND=JPIM) :: NBUGEN
INTEGER(KIND=JPIM) :: NBUGRE
INTEGER(KIND=JPIM) :: NSCASPE
INTEGER(KIND=JPIM) :: NSCASIG
INTEGER(KIND=JPIM) :: NSCATAB
INTEGER(KIND=JPIM) :: NSPECIO
INTEGER(KIND=JPIM) :: NIORQTYP(JPMXIORT)
INTEGER(KIND=JPIM) :: NFILETYP(JPMXFITP)

!-----------------------------------------------------------------------        

END MODULE YOMIOD
