MODULE YOMIO_SERV_FFIELD_FIFO

!**** *YOMIO_SERV_FFIELD_FIFO*  - Defines io_serv compression FIFO

!     Author. 
!     ------- 
!      Philippe Marguinaud *METEO-FRANCE*
!      Original : 01-01-2011

USE YOMIO_SERV_FFIELD, ONLY : &
         & FIFO_PAYLOAD => IO_SERV_FFIELD

#include "fifo_decl.h"

CONTAINS

#include "fifo_body.h"

END MODULE YOMIO_SERV_FFIELD_FIFO

