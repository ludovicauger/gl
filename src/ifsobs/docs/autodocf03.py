'''
 autodocf03 - auto-documentation tool for Fortran 2003.
 
 Rationale:
    doxygen doesn't work particularly well for Fortran 2003. 
     1. the documentation for type bound procedures is not linked to the documentation for the type, making it hard to navigate.
     2. the in-line documentation comment style is ugly and I prefer having the doc comments inside the entity that is being documented.
     
    Other Fortran specific tools exist e.g. python-based "FORD" is very nice, but has lots of dependencies so is difficult to install.
    I want this to be triggered by a git commit hook and don't want to require all users to install certain python packages on their system.
    
    This script is pure python, so anyone can run it without installing any packages. It is intended to be run with ifsobs F2003 source code.
    For the coding style used in ifsobs it works fine. However, it is not fully featured and running on other Fortran code will likely cause problems.
    
    Basic usage notes:
       Document code like this:
       
       type mytype
          !! This is my derived type
          integer :: i !! index of first value
          real    :: t !! temperature [k]
       contains
          procedure :: mysub
          procedure :: myfunc
       end type
       
       subroutine mysub(x,y)
          !! Multiple input parameters by 2.0
          !! Example:
          !!   Anything here is documented in a code block.
          !!     call mysub(a,b)
          real, intent(inout) :: x !! First argument
          real, intent(inout) :: y !! Second argument
          x = x * 2.0
          y = y * 2.0
       end subroutine mysub

     -this markup is similar enough to Doxygen that it wouldn't take much effort to migrate to doxygen later if required.
     
   Rules: one argument declaration per line (or documentation tool will struggle)
   
   Example usage:
      python autodocf03 <input_filename> <output_filename> | "stdout" -m <mode = "md"|"wiki"> -p <document_private> -d <only_documented>
      
      python autodocf03 myfile.F90 stdout                  # output documentation to stdout
      python autodocf03 myfile.F90 myfile.md -m md         # output to myfile.md
      
      python autodocf03 myfile.F90 myfile.md -m md -p 1    # this also outputs documentation for private members
      python autodocf03 myfile.F90 stdout -m md -d 1       # this only outputs members that have been documented

      Arguments:
            first agrugment    :: source code filename that you want to document
            second argument    :: output documentation filename
            -m                 :: output mode  ( can be "md" == markdown, "wiki" for confluence style markup, "html")
            --private | -p     :: only document public entitie
            --documented  | -d :: Do not document entities that don't have inline doc comments ("!!")

'''
import sys
import argparse

class State(object):
   ''' Class to keep track of where you are in the code while parsing line by line '''
   inside_program       = False
   inside_module        = False
   inside_type          = False
   inside_procedure     = False

class FormattedOutput(object):
   handle  = 0
   mode    = "md"
   prepend = ""
   
   def open(self,filename):
      if filename == "stdout":
         self.handle = sys.stdout
      else:
         self.handle = open(filename,"w")
         
   def close(self):
      self.handle.close()
      
   def __init__(self):
      self.mode = "md"
      self.prepend = ""
      
   def set_mode(self,mode):
      self.mode = mode
   
   def set_prepend(self,prepend_txt):
      self.prepend = prepend_txt

   def add_to_prepend(self,prepend_txt):
      self.prepend += prepend_txt

   def start_indentation(self):
      if self.mode == "wiki":
         self.add_to_prepend("")
         
      if self.mode == "md":
         self.add_to_prepend("> ")

      if self.mode == "html":
         return
      
   def end_indentation(self):
      if self.mode == "wiki":
         self.add_to_prepend("")
         
      if self.mode == "md":
         self.prepend = self.prepend[:-3]

      if self.mode == "html":
         return

   def start_code_block(self):
      if self.mode == "wiki":
         return self.prepend + "{quote}"
         
      if self.mode == "md":
         return self.prepend + "```fortran"

      if self.mode == "html":
         return "<pre>"

   def end_code_block(self):
      if self.mode == "wiki":
         return self.prepend + "{quote}"
         
      if self.mode == "md":
         return self.prepend + "```"

      if self.mode == "html":
         return "</pre>"
      
   def make_horizontal_rule(self):
      if self.mode == "wiki":
         return ""
      
      if self.mode == "md":
         return "\n"+self.prepend + "**********************************************************************************"

      if self.mode == "html":
         return "<hr>"

   def make_link(self,text,link_to):
      if self.mode == "wiki":
         return self.prepend + "["+text+"|#" + link_to + "]"
      if self.mode == "md":
         return self.prepend +"["+text+"]("+link_to+")"
      if self.mode == "html":
         return "<a href="+link_to+">"+text+"</a>"

   def make_heading(self,text,level=1,anchor=None):
      if self.mode == "wiki":
         out_text = "h"+str(level)+". "+text
         if anchor:
            out_text += "\n{anchor:"+anchor+"}"

      if self.mode == "md":
         out_text = "#"*level + " " + text
         if anchor:
            out_text += "\n<a name="+anchor+"></a>"

      if self.mode == "html":
         out_text = "<h" + str(level)+">" + text +"</h"+str(level)+">"
         if anchor:
            out_text += "\n<a name="+anchor+"></a>"

      return "\n\n" + self.prepend + out_text

   def make_paragraph(self,text):
      if self.mode in ["wiki","md"]:
         return self.prepend + text 
      if self.mode == "html":
         return "<p>"+text+"</p>"

   def make_bold(self,text):
      if self.mode == "wiki":
         return "*"+text+"*"
      if self.mode == "md":
         return "**"+text+"**"
      if self.mode == "html":
         return "<b>"+text+"</b>"

   def make_italic(self,text):
      if self.mode == "wiki":
         return "_"+text+"_"
      if self.mode == "md":
         return "__"+text+"__"
      if self.mode == "html":
         return "<i>"+text+"</i>"
      
   def make_code_block(self,text):
      if self.mode == "wiki":
         return self.prepend + "{quote}\n"+text+"\n{quote}"
      if self.mode == "md":
         return self.prepend + "```fortran\n"+text+"\n "+self.prepend+"```"
      if self.mode == "html":
         return "<pre>"+text+"</pre>"
      
   def make_table_headings(self,elements,padding=None):
      if self.mode == "wiki":
         out_text = "|| "
         
         for i in elements:
            out_text += str(i).replace('\n','') + "||"

      if self.mode == "md":

         out_text = self.prepend
         
         for i in elements:
            col_heading_str = str(i).replace('\n','')
            if padding:
               required_padding = padding - len(col_heading_str)
            else:
               required_padding = 0
            out_text +=  col_heading_str + " "*required_padding + "|"

         out_text = out_text[:-1] # remove trailing pipe character
         
         out_text += "\n"+self.prepend
         
         for i in elements:
            if padding:
               underline = "-"*padding
            else:
               underline = "----"
               
            out_text += underline + "|"

         out_text = out_text[:-1] # remove trailing pipe character

      if self.mode == "html":
         out_text = "<table><tr>"

         for i in elements:
            col_heading_str = str(i).replace('\n','')
            out_text += "<td>"+col_heading_str+"</td>"
            
         out_text += "</tr>"

      return out_text

   def make_table_row(self,elements,padding=None):
      if self.mode == "wiki":
         out_text = "|| "
         
         for i in elements:
            out_text += str(i).replace('\n','') + " |"

      if self.mode == "md":

         out_text = self.prepend
         
         for i in elements:
            col_str = str(i).replace('\n','') 
            if padding:
               required_padding = padding - len(col_str)
            else:
               required_padding = 0
            out_text += col_str + " "*required_padding + "|"

         out_text = out_text[:-1] # remove trailing pipe character

      if self.mode == "html":
         out_text = "<tr>"

         for i in elements:
            col_str = str(i).replace('\n','')
            out_text += "<td>"+col_str+"</td>"
            
         out_text += "</tr>"

      return out_text


   def end_table(self,padding=None):
      if mode == "html":
         return "</table>"
      else:
         return ""

         

         
class Doc(object):
   ''' Class to store documentation strings extracted from the code
       Also includes state information to know which string is being filled for multi-line comments.
   '''
   description = ""
   example     = ""
   author      = ""
   usage       = ""
   filling_description = True
   filling_example     = False
   filling_author      = False
   filling_usage       = False
  
   def is_empty(self):
      return (self.description == "")and(self.example == "")and(self.author == "")

   def __init__(self):
      self.description = ""
      self.example     = ""
      self.author      = ""
      self.usage       = ""
      self.filling_description = True
      self.filling_example     = False
      self.filling_author      = False
      self.filling_usage       = False

class EntityState(object):
   inside_contains = False
   is_public       = False
   
class ProcedureEntity(object):
   name          = ""
   alias_name    = ""
   signature     = ""
   arguments     = []
   argument_vars = []
   result        = []
   result_var    = []
   bound_to      = ""
   is_public     = False
   is_function   = False
   doc           = Doc()
   state         = EntityState()

   def __init__(self):
      self.name          = ""
      self.alias_name    = ""
      self.signature     = ""
      self.arguments     = []
      self.argument_vars = []
      self.result        = []
      self.result_var    = []
      self.bound_to      = ""
      self.is_public     = False
      self.is_function   = False
      self.doc           = Doc()
      self.state         = EntityState()
      
   def print_summary(self, out=FormattedOutput(), only_public=False,starting_level=0):
      if only_public and not self.is_public:
         return
      
      name_str = ""
      if self.bound_to != "":
         name_str = self.bound_to + "%" + self.name + "()"
      else:
         name_str = self.name
      print >> out.handle,out.make_heading(name_str,level=starting_level+1)
      sign_str = out.make_bold("signature : "+self.signature).replace('\n','')
      print >> out.handle,out.make_paragraph(sign_str)
      print >> out.handle,out.make_heading("Description",level=starting_level+2)
      print >> out.handle,out.make_paragraph(self.doc.description.replace('\n',''))
      
      if self.doc.example != "":
         print >> out.handle,out.make_heading("Example",level=starting_level+2)
         print >> out.handle,out.start_code_block()
         for exline in self.doc.example.splitlines():
            print >> out.handle,out.make_paragraph(exline)
         print >> out.handle,out.end_code_block()
         
      print >> out.handle,out.make_heading("Arguments",level=starting_level+2)
      print >> out.handle,out.make_table_headings(["Name","Type","Dimension","Allocatable","Intent","Optional","Description"],padding=21)
      
      for j in self.argument_vars:
         allocatable_str = ""
         if(j.is_allocatable):
            allocatable_str = "Allocatable"

         optional_str = ""
         if(j.is_optional):
            optional_str = "OPTIONAL"

         print >> out.handle,out.make_table_row([j.name,j.type,j.dimension,allocatable_str,j.intent,optional_str,j.doc.description],padding=21)

      if self.is_function:
         j = self.result_var[0]
         allocatable_str = ""
         if(j.is_allocatable):
            allocatable_str = "Allocatable"

         print >> out.handle,out.make_table_row([j.name,j.type,j.dimension,allocatable_str,"out","",j.doc.description],padding=21)

      print >> out.handle,out.end_table()

   
class VariableEntity(object):
   name        = ""
   type        = ""
   intent      = ""
   is_allocatable = False
   is_optional = False
   dimension   = ""
   is_public   = False
   doc         = Doc()
   state       = EntityState()

   def __init__(self):
      self.name        = ""
      self.type        = ""
      self.intent      = ""
      self.allocatable = False
      self.dimension   = ""
      self.is_public   = False
      self.doc         = Doc()
      self.state       = EntityState()
     

class TypeEntity(object):
   name        = ""
   attributes  = []  # list of variables in the type
   procedures  = []  # list of bound procedure names
   doc         = Doc()
   state       = EntityState()
   is_public   = True

   def __init__(self):
      self.name        = ""
      self.attributes  = []
      self.procedures  = []
      self.doc         = Doc()
      self.state       = EntityState()
      
   def print_summary(self,out=FormattedOutput(),only_public=False,starting_level=0):
      if only_public and not self.is_public:
         return

      #print >> out.handle,out.make_heading(self.name,level=starting_level+1,anchor="type-"+self.name)
      print >> out.handle,out.make_heading(self.name,level=starting_level+1)
      
      print >> out.handle,out.make_heading("Description",level=starting_level+2)
      print >> out.handle,out.make_paragraph(self.doc.description.replace('\n',''))

      if(self.doc.example != ""):
         print >> out.handle,out.make_heading("Example",level=starting_level+2)
         print >> out.handle,out.make_code_block(self.doc.example)
         
      print >> out.handle,out.make_heading("Members",level=starting_level+2)
      
      print >> out.handle,out.make_table_headings(["Name","Type","Dimension","Allocatable","Description"],padding=21)
      for i in self.attributes:
         if only_public and not i.is_public:
            continue
         allocatable_str = ""
         if(i.is_allocatable):
            allocatable_str = "allocatable"
         print >> out.handle,out.make_table_row([i.name,i.type,i.dimension,allocatable_str,i.doc.description],padding=21)

      print >> out.handle,out.end_table()
      
      print >> out.handle,out.make_heading("Procedures",level=starting_level+2)

      if len(self.procedures) > 0:
         print >> out.handle,out.make_table_headings(["Name","Description"],padding=21)
         for i in self.procedures:
            if only_public and not i.is_public:
               continue
            #proc_name_text = out.make_link(i.name,link_to="proc-"+i.bound_to +"%"+i.name)
            proc_name_text = i.name
            print >> out.handle,out.make_table_row([proc_name_text,i.doc.description],padding=21)

         print >> out.handle,out.end_table()

         # Print procedures bound to this type
         print >> out.handle,out.make_horizontal_rule()
         print >> out.handle,out.make_heading("Type-bound procedure details:",level=starting_level+2)
         out.start_indentation()
         
         for i in self.procedures:
            if only_public and not i.is_public:
               continue
            
            i.print_summary(out=out,starting_level=1)
            print >> out.handle,out.make_horizontal_rule()

         out.end_indentation()

class ProgramEntity(object):
   name        = ""
   doc         = Doc()
   state       = EntityState()

   def __init__(self):
      self.name        = ""
      self.doc         = Doc()
      self.state       = EntityState()

   def print_summary(self, out=FormattedOutput(), only_public=False,starting_level=0):
      
      print >> out.handle,out.make_heading(self.name,level=starting_level+1)
      print >> out.handle,out.make_heading("Description",level=starting_level+2)
      print >> out.handle,out.make_paragraph(self.doc.description.replace('\n',''))

      if self.doc.usage != "":
         print >> out.handle,out.make_heading("Usage",level=starting_level+2)
         print >> out.handle,out.start_code_block()
         for exline in self.doc.usage.splitlines():
            if exline.replace(" ","") != "":
               print >> out.handle,out.make_paragraph(exline)
         print >> out.handle,out.end_code_block()

      
      if self.doc.example != "":
         print >> out.handle,out.make_heading("Example",level=starting_level+2)
         print >> out.handle,out.start_code_block()
         for exline in self.doc.example.splitlines():
            print >> out.handle,out.make_paragraph(exline)
         print >> out.handle,out.end_code_block()


class ModuleEntity(object):
   name        = ""
   types       = []
   procedures  = []
   variables   = []
   doc         = Doc()
   state       = EntityState()

   def __init__(self):
      self.name        = ""
      self.types       = []
      self.procedures  = []
      self.variables   = []
      self.doc         = Doc()
      self.state       = EntityState()
      
class Root(object):
   contents    = []

   def __inti__(self):
      self.contents = []
      
      
def extract_arguments_from_call(line_str):
   # TODO: make work with multi-line continuations
   return line.lower().split('(')[1].split(')')[0].replace(' ','').split(',')

def extract_result_from_call(line_str):
   # TODO: make work with multi-line continuations
   if 'result' not in line.lower():
      return ""
   else:
      return line.lower().split('result(')[1].split(')')[0].replace(' ','').split(',')
    

def parse_type_bound_procedure(line):
   proc_name = line.lower().replace('\n','').split("::")[1].lstrip().split(" ")[0].split("!")[0]
   return proc_name



def parse_variable_entity(line):
   lline = line.lower()
   this_variable = VariableEntity()
   this_variable.name = lline.split('::')[1].lstrip().split(' ')[0].split('!')[0].replace('\n','').split("(")[0]
   this_variable.type = lline.lstrip().split(',')[0].split(' ')[0]
   if ",private" in lline.replace(" ",""):
      this_variable.is_public = False
   else:
      this_variable.is_public = True

   if ",optional" in lline.replace(" ",""):
      this_variable.is_optional = True
   else:
      this_variable.is_optional = False

   if ",allocatable" in lline.replace(" ",""):
      this_variable.is_allocatable = True
   else:
      this_variable.is_allocatable = False


   if "intent(in)" in lline.replace(" ",""):
      this_variable.intent = "in"
   elif "intent(inout)" in lline.replace(" ",""):
      this_variable.intent = "inout"
   elif "intent(out)" in lline.replace(" ",""):
      this_variable.intent = "out"

   if "(:)" in lline.replace(" ",""):
      this_variable.dimension = "1d array"
   elif "(:,:)" in lline.replace(" ",""):
      this_variable.dimension = "2d array"
   elif "(:,:,:)" in lline.replace(" ",""):
      this_variable.dimension = "3d array"
   else:
      this_variable.dimension = "scalar"

   # Extract documentation (if present)
   if '!!' in line:
      this_variable.doc.description = line.split('!!')[1]
      
   return this_variable

def detect_new_entities(current_state,line,words,entities_stack):
   new_detected = False
   
   # Detect start of new entity
   if words[0] == "module":
      current_state.inside_module   = True
      this_module = ModuleEntity()
      this_module.name = words[1]
      entities_stack.append(this_module)
      current_doc = Doc()
      new_detected = True

   if ("program " in line.lower())and(words[0][0] != "!")and("end program" not in line.lower()):
      current_state.inside_program  = True
      this_program = ProgramEntity()
      idx = words.index("program")
      this_program.name = words[idx+1]
      entities_stack.append(this_program)
      current_doc = Doc()
      new_detected = True
      
   if (words[0].replace(",","") == "type")and("type is" not in line.lower()):
      current_state.inside_type     = True
      this_type = TypeEntity()
      this_type.name = words[-1]
      entities_stack.append(this_type)
      current_doc = Doc()
      new_detected = True
   
   if ("subroutine " in line.lower())and(words[0][0] != "!")and("end subroutine" not in line.lower()):
      current_state.inside_procedure = True
      this_procedure = ProcedureEntity()
      idx = words.index("subroutine")
      this_procedure.name = words[idx+1].split('(')[0]
      this_procedure.arguments = extract_arguments_from_call(line)
      this_procedure.signature = line.lower().split('!')[0]
      entities_stack.append(this_procedure)
      current_doc = Doc()
      new_detected = True
      
   if ("function " in line.lower())and(words[0][0] != "!")and("end function" not in line.lower()):
      current_state.inside_procedure = True
      this_procedure = ProcedureEntity()
      this_procedure.is_function = True
      idx = words.index("function")
      this_procedure.name = words[idx+1].split('(')[0]
      this_procedure.arguments = extract_arguments_from_call(line)
      result = extract_result_from_call(line)
      if result == "":
         this_procedure.result = [this_procedure.name]
      else:
         this_procedure.result = result
      this_procedure.signature = line.lower().split('!')[0]
      entities_stack.append(this_procedure)
      new_detected = True
      
   return new_detected
   
def detect_end_of_current_entity(current_state,words,entities_collection,entities_stack):
   # Detect end of entity
   if len(words) > 1:
      if (words[0] == "end")and(words[1] == "module"):
         current_state.inside_module     = False
         entities_collection.contents.append(entities_stack.pop())
         
      if (words[0] == "end")and(words[1] == "program"):
         current_state.inside_program    = False
         entities_collection.contents.append(entities_stack.pop())
         
      if (words[0] == "end")and(words[1] == "type"):
         current_state.inside_type       = False
         entities_collection.contents.append(entities_stack.pop())

      if (words[0] == "end")and(words[1] == "subroutine"):
         current_state.inside_procedure  = False
         entities_collection.contents.append(entities_stack.pop())
         
      if (words[0] == "end")and(words[1] == "function"):
         current_state.inside_procedure  = False
         entities_collection.contents.append(entities_stack.pop())

   return

def parse_doc_comments(words,line,entities_stack):
   if words[0][0:2] == "!!":
         
      # Detect "Example:" keyword
      if("Example:" in line.split('!!')[1]):
         entities_stack[-1].doc.filling_description = False
         entities_stack[-1].doc.filling_example     = True
         entities_stack[-1].doc.filling_author      = False
         entities_stack[-1].doc.filling_usage       = False

      # Detect "Author" keyword
      if("Author" in line.split('!!')[1]):
         entities_stack[-1].doc.filling_description = False
         entities_stack[-1].doc.filling_example     = False
         entities_stack[-1].doc.filling_author      = True
         entities_stack[-1].doc.filling_usage       = False

      # Detect "Usage:" keyword
      if("Usage:" in line.split('!!')[1]):
         entities_stack[-1].doc.filling_description = False
         entities_stack[-1].doc.filling_example     = False
         entities_stack[-1].doc.filling_author      = False
         entities_stack[-1].doc.filling_usage       = True

      if entities_stack[-1].doc.filling_description:
         entities_stack[-1].doc.description += line.split('!!')[1]
         
      if entities_stack[-1].doc.filling_example:
         # trim out "Example:" tag from example string
         example_str = line.split('!!')[1].replace("Example:","")
         entities_stack[-1].doc.example += example_str

      if entities_stack[-1].doc.filling_usage:
         # trim out "Usage:" tag from usage string
         usage_str = line.split('!!')[1].replace("Usage:","")
         entities_stack[-1].doc.usage += usage_str

      if entities_stack[-1].doc.filling_author:
         entities_stack[-1].doc.author += line.split('!!')[1]
             
      return True
   else:
      return False

def parse_type_info(entities_stack,line,only_public=False):
   if entities_stack[-1].state.inside_contains:
      # Parse member procedures
      if "procedure" in line.lower():
         # Detect if specified not to mention procedures in documentation
         #  Explanation:    Fortran privacy is specified at the module level, not the type level
         #                  If you have an abstract base class and derive new types from the base class
         #                  Then a procedure that was labelled private is not accessible to the derived classes.
         #                  This is annoying as it means that internal (should be private) procedures that aren't
         #                  intended to be part of the public API, cannot be labelled "private" or the derived classes can't use them.
         #                  In order to not expose this internal functionality to the public API, you can specifically specify
         #                  not to document the procedures using "!! DO NOT DOCUMENT"
         if "DO NOT DOCUMENT" in line:
            return
         
         this_proc = ProcedureEntity()
         # detect alias names of the form:   procedure(generic_open), deferred :: open
         if "procedure(" in line.lower().replace(" ",""):
            this_proc.alias_name = line.lower().replace(" ","").split("(")[1].split(")")[0]
         # detect alias names of the form:  procedure :: myproc => myproc_b
         if "=>" in line.lower():
            this_proc.alias_name = line.lower().replace(" ","").split("=>")[1].split("!")[0].replace("\n","")

         proc_name = parse_type_bound_procedure(line)
         
         this_proc.name = proc_name
         if ",private" in line.replace(' ','').lower():
            this_proc.is_public = False
         else:
            this_proc.is_public = True
         entities_stack[-1].procedures.append(this_proc)
   else:
      # Parse type attribute members
      if "::" in line.lower():
         if "DO NOT DOCUMENT" in line:  # see explanation above
            return
        
         out_variable = parse_variable_entity(line)
         entities_stack[-1].attributes.append(out_variable)

def parse_procedure_info(entities_stack,line):
   if "::" in line.lower():   # assumes variable declarations have "::" in the line somewhere
      out_variable = parse_variable_entity(line)

      # If this variable was in the argument then also store it in the procedure_entity
      if out_variable.name in entities_stack[-1].arguments:
         entities_stack[-1].argument_vars.append(out_variable)

      # If this variable was the result in a function then store it
      if out_variable.name in entities_stack[-1].result:
         entities_stack[-1].result_var.append(out_variable)


def detect_contains_statement(words,entities_stack):
   if words[0] == "contains":
      entities_stack[-1].state.inside_contains = True

def bind_procedures_to_types(entities_collection):
   # Bind type bound procedures in ProcedureEntities
   for i in entities_collection.contents:
      if type(i) is TypeEntity:
         counter = 0
         for proc in i.procedures:
            for k in entities_collection.contents:
               if type(k) is ProcedureEntity:
                  if (k.name == proc.name)or(k.name == proc.alias_name):
                     k.bound_to = i.name
                     was_public = i.procedures[counter].is_public  # remember public/private info from type bound procedure declaration
                     i.procedures[counter] = k
                     
                     # Deal with alias names (if necessary)
                     if proc.alias_name != "":
                        i.procedures[counter].name = proc.name
                        
                     i.procedures[counter].is_public = was_public  # re-insert public/private status again

            counter += 1
            

def print_summary(entities_collection,mode="md",only_public=True,only_print_documented=False,output_types=False,output_programs=False,output_procedures=False):

   formatted_output = FormattedOutput()
   formatted_output.set_mode(mode)
   formatted_output.open(out_filename)
   
   for i in entities_collection.contents:
      if output_types:
         if type(i) is TypeEntity:
            if only_print_documented and i.doc.is_empty():
               continue
            
            i.print_summary(out=formatted_output,only_public=only_public)

      if output_programs:
         if type(i) is ProgramEntity:
            if only_print_documented and i.doc.is_empty():
               continue
            
            i.print_summary(out=formatted_output,only_public=only_public)

      if output_procedures:
         if type(i) is ProcedureEntity:
            if only_print_documented and i.doc.is_empty():
               continue

            i.print_summary(out=formatted_output,only_public=only_public)

   
   formatted_output.close()
   

if __name__ == "__main__":

   # Parse input arguments
   parser = argparse.ArgumentParser()
   parser.add_argument("input",  help="input filename")
   parser.add_argument("output", help="output filename")
   parser.add_argument("-p", "--private", help="output private members")
   parser.add_argument("-d", "--documented", help="only output documented members")
   parser.add_argument("--types", help="output documentation for types")
   parser.add_argument("--programs", help="output documentation for programs")
   parser.add_argument("--procedures", help="output documentation for procedures")
   parser.add_argument("-m", "--mode",   help="output mode (md|wiki|html)")
   args = parser.parse_args()

   in_filename = args.input
   out_filename = args.output
   if args.private:
      only_public = False
   else:
      only_public = True
   if args.documented:
      only_documented = True
   else:
      only_documented = False
   if args.types:
      output_types = True
   else:
      output_types = False
   if args.programs:
      output_programs = True
   else:
      output_programs = False
   if args.procedures:
      output_procedures = True
   else:
      output_procedures = False
   if args.mode:
      if args.mode not in ["md","wiki","html"]:
         print "ERROR: supplied output mode not supported : ",args.mode
         sys.exit(1)
      mode = args.mode
   else:
      mode = "md"

   entities_collection = Root()
   current_state = State()
   
   # Iterate through the file line by line
   entities_stack = []
   with open(in_filename) as f:
      for line in f:
         words = line.replace('\n','').lower().lstrip().split(" ")

         # Parse the line
         new_detected = detect_new_entities(current_state,line,words,entities_stack)
         if new_detected:
            continue
         
         detect_end_of_current_entity(current_state,words,entities_collection,entities_stack)

         detect_contains_statement(words,entities_stack)

         # Detect documentation comment
         doc_detected = parse_doc_comments(words,line,entities_stack)
         if doc_detected:
             continue
          
         # Parsing specific for types
         if current_state.inside_type:
            parse_type_info(entities_stack,line,only_public)
            continue

         # Parsing specific for procedures
         if current_state.inside_procedure:
            parse_procedure_info(entities_stack,line)
            continue

         if words[0] == "public":
            entities_stack[-1].is_public = True

   # Bind type bound procedures in ProcedureEntities
   bind_procedures_to_types(entities_collection)

   # Summary output
   print_summary(entities_collection,mode=mode,only_public=only_public,only_print_documented=only_documented,output_types=output_types,output_programs=output_programs,output_procedures=output_procedures)
         
      
