MODULE YOMIO_SERV_CFIELD_FIFO

!**** *YOMIO_SERV_CFIELD_FIFO*  - Defines io_serv write FIFO 
!                                 (filled in io_serv_compress.F90)

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

USE YOMIO_SERV_CFIELD, ONLY : &
         & FIFO_PAYLOAD => IO_SERV_CFIELD

#include "fifo_decl.h"

CONTAINS

#include "fifo_body.h"

END MODULE YOMIO_SERV_CFIELD_FIFO
