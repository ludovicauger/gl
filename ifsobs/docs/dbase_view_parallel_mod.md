

# view_send
**signature :   function view_send(view,to,tag,block,buffer) result(len_msg)**


## Description
 Message passing send of dbase_view object to the specified task.


## Example
```fortran
  

   Blocking message passing send:
       rc = view_send(myview,to=3,tag=12) 

   Non-blocking message passing send
       rc = view_send(myview,to=3,tag=12,block=.false.,buffer=myarr)

```


## Arguments
Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
view                 |class(abstract_dbase_view)|scalar               |                     |in                   |                     | View that you want to send
tag                  |integer(kind=jpin)   |scalar               |                     |in                   |                     | Message tag         
to                   |integer(kind=jpin)   |scalar               |                     |in                   |                     | PE to which to send to the view
block                |logical              |scalar               |                     |in                   |OPTIONAL             | Use blocking message passing (default = .true.)
buffer               |type(msg_store)      |scalar               |                     |inout                |OPTIONAL             | List storing multiple sent messages
len_msg              |integer(kind=jpin)   |scalar               |                     |out                  |                     | Length of sent message



# view_recv
**signature :    function view_recv(view,tag,block,from) result(msg_len)**


## Description
 Message passing receive of dbase_view object from message with the supplied tag.


## Example
```fortran
  

       rc = view_recv(myview,tag=12)

```


## Arguments
Name                 |Type                 |Dimension            |Allocatable          |Intent               |Optional             |Description          
---------------------|---------------------|---------------------|---------------------|---------------------|---------------------|---------------------
view                 |class(abstract_dbase_view)|scalar               |                     |out                  |                     | Recieved view       
tag                  |integer(kind=jpin)   |scalar               |                     |in                   |                     | Message tag         
from                 |integer(kind=jpin)   |scalar               |                     |out                  |OPTIONAL             | PE from which this message was received
block                |logical              |scalar               |                     |in                   |OPTIONAL             | Use blocking message passing (default = .true.)
msg_len              |integer(kind=jpin)   |scalar               |                     |out                  |                     | Length of received message

