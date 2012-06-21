
!*    NAMELIST NAMBUFR - BUFR PARAMETERS

!        D. VASILJEVIC   ECMWF     15/9/94

#ifdef DOC

!     NAME      TYPE                  MEANING
!     ----      ----                  -------
!     LCONVF      L       SWITCH FOR CONVENTIONAL FILE DATA
!     LTOVSF      L       SWITCH FOR TOVS FILE DATA
!     LATOVF      L       SWITCH FOR ATOVS FILE DATA
!     LSCATF      L       SWITCH FOR ERS1 FILE DATA
!     LSSMIF      L       SWITCH FOR SSMI FILE DATA
!     LGEOSF      L       SWITCH FOR GEOS FILE DATA
!     LAUXBF      L       SWITCH FOR AUX. BUFR FILE DATA
!     LFDBBF      L       SWITCH FOR TEMPORRAY FEEDBACK BUFR FILE

!     NBFDATE     I       BUFR FILES DATE
!     NBFTIME     I       BUFR FILES TIME


!     LBUFRFC     L       BUFR FORMAT CHECKING SWITCH
!     LBFCFAIL    L       BUFR FORMAT CHECKING FAIL SWITCH
!     LBIGVALU    L       BUFR PACKING OF BIG VALUES SWITCH
!     LSPEEDUP    L       BUFR SOFTWARE SPEEDUP SWITCH
!     LBSSPLIT    L       BUFR SOFTWARE MULTI SUBSET SPLIT SWITCH
!     LBSCOMPR    L       BUFR SOFTWARE MULTI SUBSET COMPRESS
!     LHATBUEN    L       BUFR HAT ENCODER IN OPERATION
!     LBOPRPRO    L       BUFR OBS. PRE-PROCESSING

!     LIBUFMER    L       INPUT BUFR OBS. MEMORY RESIDENT
!     LOBUFMER    L       OUTPUT BUFR OBS. MEMORY RESIDENT

!     NMXGIBUL    I       MAX. LEN. OF GLOBAL (INTEGER) INPUT BUFR
!                         ARRAY
!     NMXGRBUL    I       MAX. LEN. OF GLOBAL (REAL) INPUT BUFR
!                         ARRAY
!     NMXBR       I       MAX. NO. OF BUFR REPORTS
!     NPBFLI      I       MAX. LEN. OF BUFR RECORD
!     NPSUP       I       LEN. BUFR SUPP. ARRAY
!     NPSEC0      I       LEN. OF BUFR SEC. 0 ARRAY
!     NPSEC1      I       LEN. OF BUFR SEC. 1 ARRAY
!     NPSEC2      I       LEN. OF BUFR SEC. 2 ARRAY
!     NPSEC3      I       LEN. OF BUFR SEC. 3 ARRAY
!     NPSEC4      I       LEN. OF BUFR SEC. 4 ARRAY
!     NPKEY       I       LEN. OF BUFR KEY ARRAY
!     NPELEM      I       LEN. "DESCRIPTOR" ARRAY
!     NPVALS      I       LEN. OF BUFR VALUES ARRAY
!     NPCVALS     I       LEN. OF BUFR CHARACTER ARRAY
!     NPDREP      I       LEN. OF BUFR "DELAYED" (?)

!     NPPLELM            I      MAX FIRST DIMENSION OF PLATFORMS BUFR
!                               VALUES ARRAY
!     NPPLPKT            I      MAX NUMBER OF PLATFORMS REPORTS TO BE
!                               COMPRESSED 
!     NPPLPFM            I      MAX NUMBER OF PLATFORMSTO BE
!                               ACCUMULATED
!     NPTSELM            I      MAX FIRST DIMENSION OF SATEM/TOVS BUFR
!                               VALUES ARRAY
!     NPTSPKT            I      MAX NUMBER OF SATEM/TOVS REPORTS TO BE
!                               COMPRESSED 
!     NPTSPFM            I      MAX NUMBER OF SATEM/TOVS PLATFORMS TO BE
!                               ACCUMULATED
!     NPATSELM           I      MAX FIRST DIMENSION OF ATOVS BUFR
!                               VALUES ARRAY
!     NPATSPKT           I      MAX NUMBER OF ATOVS REPORTS TO BE
!                               COMPRESSED 
!     NPATSPFM           I      MAX NUMBER OF ATOVS PLATFORMS TO BE
!                               ACCUMULATED
!     NPSMELM            I      MAX FIRST DIMENSION OF SSMI BUFR
!                               VALUES ARRAY
!     NPSMPKT            I      MAX NUMBER OF SSMI REPORTS TO BE
!                               COMPRESSED 
!     NPSMPFM            I      MAX NUMBER OF SSMI PLATFORMS TO BE
!                               ACCUMULATED
!     NPSCELM            I      MAX FIRST DIMENSION OF SCAT BUFR
!                               VALUES ARRAY
!     NPSCPKT            I      MAX NUMBER OF SCAT REPORTS TO BE
!                               COMPRESSED 
!     NPSCPFM            I      MAX NUMBER OF SCAT PLATFORMS TO BE
!                               ACCUMULATED
!
!     NBUFRED            I      LIST OF BUFR EDDITIONS ACCEPTABLE
!     NPBUFRE            I      LEN. OF NBUFRED

#endif
      NAMELIST/NAMBUFR/
     & LCONVF  ,LTOVSF  ,LATOVF  ,LSCATF  ,LSSMIF  ,LGEOSF
     & ,LAUXBF  ,LFDBBF

     & ,LBUFRFC ,LBIGVALU,LSPEEDUP,LBOPRPRO,LIBUFMER,LOBUFMER
     & ,LBSSPLIT,LBSCOMPR,LHATBUEN,LBUFRFC ,LBFCFAIL

     & ,NBFDATE ,NBFTIME

     & ,NMXGIBUL,NMXGRBUL,NMXBR   ,NPBFLI
     & ,NPSUP   ,NPSEC0  ,NPSEC1  ,NPSEC2  ,NPSEC3  ,NPSEC4  ,NPKEY
     & ,NPELEM  ,NPVALS  ,NPCVALS ,NPDREP

     & ,NPPLELM ,NPPLPKT ,NPPLPFM
     & ,NPTSELM ,NPTSPKT ,NPTSPFM ,NPATSELM,NPATSPKT,NPATSPFM
     & ,NPSMELM ,NPSMPKT ,NPSMPFM ,NPSCELM ,NPSCPKT ,NPSCPFM

     & ,NBUFRED ,NPBUFRE

!-----------------------------------------------------------------------



