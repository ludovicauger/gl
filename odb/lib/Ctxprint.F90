SUBROUTINE ctxprint(print_it, msg, dbname)
#include "tsmbkind.h"

!-- A dummy context print for IFS-independent libodbcore
implicit none
INTEGER_M       , intent(in) :: print_it
character(len=*), intent(in) :: msg, dbname
END SUBROUTINE ctxprint
