      SUBROUTINE SUIOD(CDRUN)

!**** SUBROUTINE SUIOD - DEFINE I/O DEVICE NUMBERS                             

!        D. VASILJEVIC   ECMWF     30/9/94                                      

!**   PURPOSE                                                                   
!     -------                                                                   

!        DEFINE I/O DEVICE NUMBERS                                              

!**   INTERFACE                                                                 
!     ---------                                                                 

!        CALL SUIOD(CDRUN)
!     WHERE:
!           CDRUN  = RUN NAME

!        SUIOD IS CALLED BY

!**   METHOD                                                                    
!     ------                                                                    

!**   EXTERNALS
!     ---------

!        READNL - READ NAMELIST


!-----------------------------------------------------------------------        


      USE YOMIOD   , ONLY : LBUFERIO ,LIEEEIN  ,LIEEEOUT ,LOBUFSIN ,
     &            LOCMASIN ,NOUT     ,NCONVIO  ,NTOVSIO  ,NATOVIO  ,
     &            NSCATIO  ,NSSMIIO  ,NGEOSIO  ,NA1BUIO  ,NA2BUIO  ,
     &            NSIMUIO  ,NOCMAIO  ,NCMAIO   ,NACMAO   ,NTEMPBF  ,
     &            NFBBOI   ,NBUGDE   ,NBUGEN   ,NBUGRE   ,NSCASPE  ,
     &            NSCASIG  ,NSCATAB  ,NSPECIO  ,NIORQTYP ,NFILETYP ,
     &            lnewcmaio, lnewbufrio, lsyncwrite, lsyncread
      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,CSCATIO  ,
     &            CSSMIIO  ,CGEOSIO  ,CA1BUIO  ,CA2BUIO  ,CSIMUIO  ,
     &            COCMAIO  ,CCMAIO   ,CACMAO   ,CFBBOI   ,CTEMPBF  ,
     &            CBUGDE   ,CBUGEN   ,CBUGRE   ,CSCASPE  ,CSCASIG  ,
     &            CSCATAB  ,CSPECIO

      USE YOMMPP   , ONLY : L_SUIOD_CALLED, nonparallel


#include "implic.h"
      CHARACTER*(*)
     & CDRUN
!*
!-----------------------------------------------------------------------

!        1.             DEFINE I/O DEVICE NUMBERS                               
!                       -------------------------                               

 1    
     &  CONTINUE                                                                  

      if (nonparallel == 0) then
         if (L_suiod_called) goto 2
      endif

!*          1.1         INPUT/OUTPUT/NAMELIST (DONE IN SUINOUT)


!*          1.2         INPUT/OUTPUT BUFR FILES:
!                       1. CONVENTIONAL (GTS)
!                       2. TOVS
!                       3. ATOVS
!                       4. SCATTEROMETER
!                       5. SSMI/TRMM
!                       6. GEOSTATIONARY SAT.
!                       7. AUX.1
!                       8. AUX.5

      NCONVIO( 1)  = 11
      CCONVIO( 1)  = 'CONVIO01'
      NTOVSIO( 1)  = 12
      CTOVSIO( 1)  = 'TOVSIO01'
      NATOVIO( 1)  = 51
      CATOVIO( 1)  = 'ATOVIO01'
      NSCATIO( 1)  = 13
      CSCATIO( 1)  = 'SCATIO01'
      NSSMIIO( 1)  = 46
      CSSMIIO( 1)  = 'SSMIIO01'
      NGEOSIO( 1)  = 56
      CGEOSIO( 1)  = 'GEOSIO01'
      NA1BUIO( 1)  = 14
      CA1BUIO( 1)  = 'A1BUIO01'
      NA2BUIO( 1)  = 15
      CA2BUIO( 1)  = 'A2BUIO01'

      NCONVIO( 2)  = 18
      CCONVIO( 2)  = 'CONVIO02'
      NTOVSIO( 2)  = 19
      CTOVSIO( 2)  = 'TOVSIO02'
      NATOVIO( 2)  = 52
      CATOVIO( 2)  = 'ATOVIO02'
      NSCATIO( 2)  = 20
      CSCATIO( 2)  = 'SCATIO02'
      NSSMIIO( 2)  = 47
      CSSMIIO( 2)  = 'SSMIIO02'
      NGEOSIO( 2)  = 57
      CGEOSIO( 2)  = 'GEOSIO02'
      NA1BUIO( 2)  = 21
      CA1BUIO( 2)  = 'A1BUIO02'
      NA2BUIO( 2)  = 22
      CA2BUIO( 2)  = 'A2BUIO02'

      NCONVIO( 3)  = 25
      CCONVIO( 3)  = 'CONVIO03'
      NTOVSIO( 3)  = 26
      CTOVSIO( 3)  = 'TOVSIO03'
      NATOVIO( 3)  = 53
      CATOVIO( 3)  = 'ATOVIO03'
      NSCATIO( 3)  = 27
      CSCATIO( 3)  = 'SCATIO03'
      NSSMIIO( 3)  = 48
      CSSMIIO( 3)  = 'SSMIIO03'
      NGEOSIO( 3)  = 58
      CGEOSIO( 3)  = 'GEOSIO03'
      NA1BUIO( 3)  = 28
      CA1BUIO( 3)  = 'A1BUIO03'
      NA2BUIO( 3)  = 29
      CA2BUIO( 3)  = 'A2BUIO03'

      NCONVIO( 4)  = 32
      CCONVIO( 4)  = 'CONVIO04'
      NTOVSIO( 4)  = 33
      CTOVSIO( 4)  = 'TOVSIO04'
      NATOVIO( 4)  = 54
      CATOVIO( 4)  = 'ATOVIO04'
      NSCATIO( 4)  = 34
      CSCATIO( 4)  = 'SCATIO04'
      NSSMIIO( 4)  = 49
      CSSMIIO( 4)  = 'SSMIIO04'
      NGEOSIO( 4)  = 59
      CGEOSIO( 4)  = 'GEOSIO04'
      NA1BUIO( 4)  = 35
      CA1BUIO( 4)  = 'A1BUIO04'
      NA2BUIO( 4)  = 36
      CA2BUIO( 4)  = 'A2BUIO04'

      NCONVIO( 5)  = 39
      CCONVIO( 5)  = 'CONVIO05'
      NTOVSIO( 5)  = 40
      CTOVSIO( 5)  = 'TOVSIO05'
      NATOVIO( 5)  = 55
      CATOVIO( 5)  = 'ATOVIO05'
      NSCATIO( 5)  = 41
      CSCATIO( 5)  = 'SCATIO05'
      NSSMIIO( 5)  = 50
      CSSMIIO( 5)  = 'SSMIIO05'
      NGEOSIO( 5)  = 60
      CGEOSIO( 5)  = 'GEOSIO05'
      NA1BUIO( 5)  = 42
      CA1BUIO( 5)  = 'A1BUIO05'
      NA2BUIO( 5)  = 43
      CA2BUIO( 5)  = 'A2BUIO05'

!*          1.3         INPUT SIMULATED OBS. FILE(S)

      NSIMUIO(1)  = 16
      CSIMUIO(1)  = 'SIMUIO01'

      NSIMUIO(2)  = 23
      CSIMUIO(2)  = 'SIMUIO02'

      NSIMUIO(3)  = 30
      CSIMUIO(3)  = 'SIMUIO03'

      NSIMUIO(4)  = 37
      CSIMUIO(4)  = 'SIMUIO04'

      NSIMUIO(5)  = 44
      CSIMUIO(5)  = 'SIMUIO05'

!*          1.4         INPUT OLD CMA OBS. FILE(S)

      NOCMAIO(1)  = 17
      COCMAIO(1)  = 'OCMAIO01'

      NOCMAIO(2)  = 24
      COCMAIO(2)  = 'OCMAIO02'

      NOCMAIO(3)  = 31
      COCMAIO(3)  = 'OCMAIO03'

      NOCMAIO(4)  = 38
      COCMAIO(4)  = 'OCMAIO04'

      NOCMAIO(5)  = 45
      COCMAIO(5)  = 'OCMAIO05'

!*          1.5         OUTPUT CMA FILE(S)

      NCMAIO ( 1) = 61
      CCMAIO ( 1) = 'CMA01'

      NACMAO ( 1) = 62
      CACMAO ( 1) = 'ACMA01'

!*          1.6         FEEDBACK BUFR FILES

      NFBBOI ( 1) = 71
      CFBBOI ( 1) = 'FBBOI01'

!*          1.7         TEMPORARY BUFR FILES FOR FEEDBACK/SPLIT BUFR

      NTEMPBF( 1) = 81
      CTEMPBF( 1) = 'TEMPBF01'

!*          1.8         INPUT/OUTPUT DEBUGGING FILE(S)

      NBUGDE      = 91
      CBUGDE      = 'BUGDE'

      NBUGEN      = 92
      CBUGEN      = 'BUGEN'

      NBUGRE      = 93
      CBUGRE      = 'BUGRE'

!*          1.9         SCAT. PROCESSING TABLE
!                       AND BIAS CORRECTION FILES

      NSCATAB     = 96
      CSCATAB     = 'SCATAB'
      NSCASIG     = 98
      CSCASIG     = 'SCASIG'
      NSCASPE     = 99
      CSCASPE     = 'SCASPE' 

!*          1.10        SPECTRAL FILE

      NSPECIO     = 97
      CSPECIO     = 'SPECIO'

!*          1.21        Reset filenames to enable MPP-processing

      IOFFSET = 0

      if (nonparallel == 0) then
         CALL MPP_filenames(IOFFSET)
      endif

!*                                                                              
!-----------------------------------------------------------------------        

!        2.             I/O REQUEST TYPE CODES
!                       ----------------------

 2    
     &  CONTINUE                                                                  

!*          2.1         OPEN CODES
!                        11 = OPEN FOR READ
!                        12 = OPEN FOR WRITE
!                        13 = OPEN OLD UNFORMATED FILE
!                        14 = OPEN NEW UNFORMATED FILE
!                        15 = OPEN OLD FORMATED FILE
!                        16 = OPEN NEW FORMATED FILE

      NIORQTYP( 1)=11
      NIORQTYP( 2)=12
      NIORQTYP( 3)=13
      NIORQTYP( 4)=14
      NIORQTYP( 5)=15
      NIORQTYP( 6)=16
      NIORQTYP( 7)= 0
      NIORQTYP( 8)= 0
      NIORQTYP( 9)= 0
      NIORQTYP(10)= 0

!*          2.2         READ CODES
!                        21 = READ A RECORD FROM A FILE

      NIORQTYP(11)=21
      NIORQTYP(12)= 0
      NIORQTYP(13)= 0
      NIORQTYP(14)= 0
      NIORQTYP(15)= 0
      NIORQTYP(16)= 0
      NIORQTYP(17)= 0
      NIORQTYP(18)= 0
      NIORQTYP(19)= 0
      NIORQTYP(20)= 0

!*          2.3         WRITE CODES
!                        31 = WRITE A RECORD ONTO A FILE

      NIORQTYP(21)=31
      NIORQTYP(22)= 0
      NIORQTYP(23)= 0
      NIORQTYP(24)= 0
      NIORQTYP(25)= 0
      NIORQTYP(26)= 0
      NIORQTYP(27)= 0
      NIORQTYP(28)= 0
      NIORQTYP(29)= 0
      NIORQTYP(30)= 0

!*          2.4         CLOSE CODES
!                        41 = CLOSE FILE

      NIORQTYP(31)=41
      NIORQTYP(32)= 0
      NIORQTYP(33)= 0
      NIORQTYP(34)= 0
      NIORQTYP(35)= 0
      NIORQTYP(36)= 0
      NIORQTYP(37)= 0
      NIORQTYP(38)= 0
      NIORQTYP(39)= 0
      NIORQTYP(40)= 0

!*          2.5         REWIND CODES
!                        51 = REWIND FILE

      NIORQTYP(41)=51
      NIORQTYP(42)= 0
      NIORQTYP(43)= 0
      NIORQTYP(44)= 0
      NIORQTYP(45)= 0
      NIORQTYP(46)= 0
      NIORQTYP(47)= 0
      NIORQTYP(48)= 0
      NIORQTYP(49)= 0
      NIORQTYP(50)= 0
!*                                                                              
!-----------------------------------------------------------------------        

!        3.             I/O FILE TYPES
!                       --------------

 3    
     &  CONTINUE                                                                  

!*          3.1         NAMELIST FILE

      NFILETYP( 1)= 1

!*          3.2         ORDINARY UNFORMATED FORTRAN FILE

      NFILETYP( 2)= 2

!*          3.3         BUFR TYPE FILE

      NFILETYP( 3)= 3

!*          3.4         CMA TYPE FILE

      NFILETYP( 4)= 4

!*          3.5         NON-ORDINARY/BUFR/CMA TYPE FILE

      NFILETYP( 5)= 5

!*          3.6         ORDINARY FORMATED FORTRAN FILE

      NFILETYP( 6)= 6

!*          3.7         RESERVED

      NFILETYP( 7)= 0
      NFILETYP( 8)= 0
      NFILETYP( 9)= 0
      NFILETYP(10)= 0
!*                                                                              
!-----------------------------------------------------------------------        

!        4.             PRELIMINARY NAMELIST READ                               
!                       -------------------------

 4    
     &  CONTINUE                                                                  
      IF(CDRUN.NE.'NOT DEF.')                 THEN

!*          4.1         PRESET

        LBUFERIO = .FALSE.
        LIEEEIN  = .FALSE.
        LIEEEOUT = .FALSE.
        LOBUFSIN = .TRUE.
        LOCMASIN = .TRUE.

        lnewcmaio  = .true.
        lnewbufrio = .false.
        lsyncwrite = .true.
        lsyncread  = .true.
        nsynclim   = 128 * 1024

!-- We may NOT want to use large block synchronized read/write
!   if enviromental value PARALLEL_SYNCREAD/WRITE is set to 0.
!   A typical case involves I/O from/to MRFS, where no sync
!   option is preferred.

        if (lsyncread) then
           idefread = 1
        else
           idefread = 0
        endif
        call util_igetenv('PARALLEL_SYNCREAD',idefread,isyncread)
        lsyncread = (isyncread == 1)

        if (lsyncwrite) then
           idefwrite = 1
        else
           idefwrite = 0
        endif
        call util_igetenv('PARALLEL_SYNCWRITE',idefwrite,isyncwrite)
        lsyncwrite = (isyncwrite == 1)

!*          4.2         GET NAMELIST

        CALL READNL('NAMIO')

!*          4.3         CROSS-CHECK IT

        IF(LBUFERIO)      THEN
          WRITE(NOUT,'(''0****************'')')
          WRITE(NOUT,'('' SUBROUTINE SUIOD'')')
          WRITE(NOUT,'('' I/O BUFFER IN/OUT OPTION TAKEN AWAY'')')
          WRITE(NOUT,'('' RESET YOUR LBUFERIO NAMELIST/SCRIPT'',
     &     '' VARIABLE TO FALSE'')')
          WRITE(NOUT,'('' ****************'')')
          CALL ENDRUN  
        ENDIF
      ENDIF
!*                                                                              
!-----------------------------------------------------------------------        

!        5.             I/O UNITS SETUP COMPLETED                               
!                       -------------------------

 5    
     &  CONTINUE                                                                  
      IF(CDRUN.NE.'NOT DEF.')                 THEN
        WRITE(NOUT,'(''0I/O UNITS SETUP'')')
      ENDIF
!*                                                                              
!-----------------------------------------------------------------------        

!        6.             RETURN
!                       ------

 6    
     &  CONTINUE                                                                  

      if (nonparallel == 0) then
         L_suiod_called = .TRUE.
      endif

      RETURN
      END SUBROUTINE SUIOD
