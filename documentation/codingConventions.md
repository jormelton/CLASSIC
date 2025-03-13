# CLASSIC coding conventions {#codingConventions}

This page outlines the coding conventions adhered to in the CLASSIC source code. Some rules are marked as (**required**), and should be followed at all times unless it is breaking to the code. Other rules are (*suggested*), meaning it is a good idea to follow them, but failing to do so will not necessarily be grounds for rejecting the code from integration. Presently, the CLASSIC code base does not fully follow its own code conventions. Put simply, parts of the codebase originated in the 1980s, it is extensive, and refactoring takes time and resources. CLASSIC code will be refactored to comply as opportunities arise but all new code or modifications should meet these coding conventions.

## General principles

CLASSIC code developers should follow best practices for scientific computing (e.g. many of these are taken from Wilson et al. 2014 \cite Wilson2014-ok). Some considerations:

1. **Write programs for people, not computers.** You will spend more time reading code than writing it.
   * Break the code up into meaningful chunks that do limited numbers of things.
   * Make any names consistent, distinctive, and meaningful.
   * Make code style and formatting consistent, i.e. follow the rules laid out below.
  
2. **Don't repeat yourself (or others)**. Multiple instances of code doing the same thing is hard to maintain.
   * Modularize the code; don't copy and paste. Modularized code is also intrinsically easier to understand because code has single purposes.

3. **Plan for mistakes**. People are, well, people. Use 'defensive programming'.
  * Use assertions to ensure the program is running as expected. E.g. if a negative value of something is never supposed to happen, put in a check for negative values and cause the program to exit should that condition arise (with an appropriate and descriptive message explaining the issue).
  * Turn bugs into test cases. E.g. negative specific humidity comes in with a met forcing dataset and causes mayhem. Fix the issue and then add in a check so that negative values can be more easily found in the future.

4. **Document well!** Good documentation helps people understand the code (and the science). CLASSIC documentation should detail both the science (via doxygen) and the procedural (in the code) information needed to understand the model.
    * Document design and purpose of the code, not its simple mechanics.
    * From \cite Wilson2014-ok "If a substantial description of the implementation of a piece of software is needed, it is better to refactor code in preference to explaining how it works, i.e., rather than write a paragraph to explain a complex piece of code, reorganize the code itself so that it doesn’t need such an explanation. This may not always be possible some pieces of code are intrinsically difficult, but the onus should always be on the author to convince their peers of that."

## Language and Units
* Program components and comments should be written in simple English unless there exists a very good reason for not doing so (**required**)
    * Program components include variables, functions, subroutines, modules, filenames, and other constructs
    * Always bear in mind that your code may be read by people who are not proficient English speakers
* Variables, subroutines, functions, and modules should have names which clearly represent their intended functions (**required**)
    * Single-letter variables are acceptable only for transient use where the code is easily readable and understood.
      * E.g. variable `i` as used in:
``` 
do i = 1, 10
  ...
end do
```
* Units must be clearly stated in comments (**required**)
    * SI units are preferred unless there is a good reason not to use them
    * Standard SI prefixes may be used
    * Use doxygen compatible formatting (see the code for examples)

### Case conventions
* CLASSIC adopts camelCase for most of its subroutine and variable naming, so contributors are expected to do the same (**required**)

## Free-Form Fortran
* Free-form Fortran is the standard for this codebase; source code files should have a suffix of .f90 or .F90 (**required**)
    * The .F90 suffix is reserved for files that contain precompiler directives.
    * Presently the [Fortran 2008 standard](https://wg5-fortran.org/f2008.html) is supported.

## General Structure
* Modules should always have their own file (**required**)
* Related functions, subroutines, and variables should be grouped together into modules with descriptive names (*suggested*)
* Modules, functions, and subroutines should always end with their own name, as in the example below, to help delineate the extent of that construct within the source code (**required**)
```
module foo
      ...
end module foo

subroutine bar( )
      ...
end subroutine bar

integer function moo( )
      ...
end function moo
```

### Whitespace
* Two-space indentation blocks will be used for this codebase (**required**)
    * Tabs are not to be used in place of spaces
* Block comments should follow the same whitespace guideline as the code block they are contained within (**required**)
* Trailing whitespace should be eliminated from every line (*suggested*)
```
do i = 1, 50
      if (MODULO(i, 5) == 0) then
        call someRoutine(i)
        ! this is a comment block
        ! using the same whitespace guideline as
        ! the code block in which it is contained
      end if
end do
```

### Alignment
* Effort should be made to align the attributes of code segments if readability will be improved (*suggested*)
    * Only do this if it won't add excessive whitespace
```
real, intent(in)    :: inputArgument
real, intent(inout) :: inputOutputArgument
real, intent(out)   :: outputArgument

rmlmossac_t   => ctem_tile%rmlmossac_t
gppmossac_t   => ctem_tile%gppmossac_t
litrmsmossrow => vrot%litrmsmoss
Cmossmasrow   => vrot%Cmossmas
dayl_maxrow   => vrot%dayl_max
sdeprot       => class_rot%sdeprot
RADJROW       => class_rot%RADJROW
```

### Line Length and Continuation
* Maximum line length should be 120 characters including indentation (*suggested*)
    * This increases readability of code, and applies to comments as well
* Continuation lines will have an ampersand at the end of the line to be continued (**required**)
    * A space should be present before the ampersand, and this should all be contained within the suggested 120 character limit
    * The following line will be indented by additional whitespace at the discretion of the developer to maintain a clean look (see below)
```
character(50) :: person_one, person_two, person_three, &
                         person_four
person_one   = "Ada Lovelace"
person_three = "Alan Turing"
```

## Variable Declaration and Attributes

### Variable Description
* Variables should be described using inline comments for each variable (**required**). This is to allow better code inspection ('peeks') using modern code editors.
* Comments should be Doxygen readable, with LaTeX use where appropriate to allow for proper Doxygen rendering (**required**)
```
real, intent(out) :: RHOSROT(NL, NM) !< Density of snow \f$[kg m^{-3} ]\f$
real, intent(out) :: SNOROT (NL, NM) !< Mass of snow pack \f$[kg m^{-2} ]\f$
```

### Implicit None
* `implicit none` must be declared in **every** program component (**required**)

### Attributes
* Variable declarations must use a double colon `::` even if no other attributes are present (**required**)
    * Bad:   `integer example_variable`
    * Good:   `integer :: example_variable`

* If multiple declarations occur with the same attributes, the attributes should be listed in the same order (**required**)
```
integer, allocatable, pointer                 :: foo
integer, allocatable, pointer, dimension(:,:) :: bar
```

### Subroutine Variables
* Variables used within a subroutine should have the `intent()` attribute matching their intended use (**required**)
    * [More information on subroutines and intent can be found here](https://en.wikibooks.org/wiki/Fortran/Fortran_procedures_and_functions)
* Whenever possible, arguments passed into a subroutine should have names matching those found within the subroutine (*suggested*)
    * This applies to function calls as well
```
subroutine square_cube (i, i_squared, i_cubed)
  implicit none
  integer, intent(in)  :: i                    ! input
  integer, intent(out) :: i_squared, i_cubed   ! output
  i_squared = i ** 2
  i_cubed   = i ** 3
end subroutine square_cube

program xx
  implicit none
  integer :: i, i_squared, i_cubed
  i = 4
  call square_cube (i, i_squared, i_cubed)
  print *, "i, i^2, i^3 = ", i, i_squared, i_cubed
end program xx
```

## Fortran Modules
* Avoid using module level variables if possible (*suggested*)
* Always specify `use, only` when importing from another module (**required**)
    * This helps developers trace where variables, functions, and subroutines originate and makes the organization of the code much clearer and helps reduce clutter in the namespace.
```
module foo
          use bar, only : fun1, fun2

          ...

end module foo
```
* Entities within a module should be set to private by default, and declared public only when they are intended to be accessed from outside the module
```
module exampleModule
      implicit none
      ...

      private
      ! Sets default to private

      ...
      integer, parameter :: alpha, beta, delta, gamma
      ...

      public  :: alpha, beta
      ! Sets the specified entities to public

contains
      ...  
end module exampleModule
```

## Operators

### Array arithmetic
* Explicit indexing will be used for array arithmetic (**required**)
    * This prevents undefined behaviour caused by unintentional operations on array halos. Example (where A, B, C are 2-dimensional arrays). 
    * Bad:
```
C = A*B
```
Good: 
```
C(i,j:i,k) = A(i,j:i,k) * B(i,j:i,k)
```

### Assignment and Arithmetic Operators
* Assignment and arithmetic operators should maintain a space on either side (*suggested*)
    * This improves interpretability of arithmetic operations and assignments
```
x = ((15 - y) / (13 * z)) ** 3
```

### Relational and Logical Operators
* The new standard relational operators will be used, as shown below (*suggested*)
    * These apply to comparable data types such as `real` or `character`, and prevent accidental mixing with logical types
|Old (deprecated) syntax|New syntax|
|-----------------------|----------|
|.eq.                   | ==       |
|.ne.                   | /=       |
|.lt.                   | <        |
|.le.                   | <=       |
|.gt.                   | >        |
|.ge.                   | >=       |

* Logical variables and operations will continue to appear similar to the old relational syntax
    * `.true. .false.` variables and `.eqv. .neqv. .not. .and. .or.` operators
* Logical evaluations should *not* use redundant operations as shown below: (*suggested*)
    * Bad:
```
doProc = .true.
...
if (doProc .eqv. .true.) then
  ...
endif

if (doProc .neqv. .true.) then
  ...
endif
```
Good:
```
doProc = .true.
...
if (doProc) then
  ...
endif

if (.not. doProc) then
  ...
endif
```

## Control Flow

### Loops

* Loops will terminate with `end do` and not `continue` (**required**)
    * Each loop must terminate with its own `end do` (no sharing loop terminators)
* Loops will not be labelled with numbers as was common in older fortran (**required**)
* In the case of nested or overlapping logic constructs, **descriptive** labelling may be used to distinguish these constructs (*suggested*)
```
outer_loop: do i = 1, 10
      ...
      inner_loop: do j = 1, 20
        ...
      end do inner_loop
      ...
end do outer_loop
```


### If-Else Statements


* Positive logic should be used in if-evaluations when the contained code blocks are of comparable length (*suggested*)
    * Positive logic refers to checking that a variable is true rather than false
    * An example is given below:
```
if (exampleVariable /= 5) then
  call routineX()
else
  call routineY()
end if
```
Note the negative logic expression in the if test. This is easily refactored:
```
if (exampleVariable == 5) then
  call routineY()
else
  call routineX()
end if
```
* Include a space after the `if` and before starting the logical expression (*suggested*)
* Group compound logical expressions using parentheses (**required**)
```
if ( (a == b) .and. (b == c) ) then
end if
```

### Goto

* Goto statements are to be avoided whenever possible (what is this 1985?) (**required**). 
* If absolutely necessary, goto statements should be thoroughly documented, but it is really, really unlikely there is no acceptable alternative.

## Commenting and Documentation

* Liberal use of *useful* comments is encouraged
    * See Language and Units above for language guidelines
    * Inline comments should be descriptive and concise 
    * Longer documentation should be placed at the end of the file. This documentation can include references, equations, and figures. Please make use of this!
* Do not include manual changelogs (e.g. Mar 23 2025 JM - Fixed var whatsit) (**required**)
    * We use git. It tracks users and changes automatically
* Comments should conform to Doxygen's Fortran standards [as outlined here](http://www.doxygen.nl/manual/docblocks.html#fortranblocks)

## Code templates
Please use these templates when creating new modules, subroutines, or functions:
* [Module template](https://hackmd.io/DObjCg2nSlSgqFgj11CZ6A?view)
* [Subroutine template](https://hackmd.io/fQFkc6Z9RtudakP3OIc-cQ?view)
* [Function template](https://hackmd.io/PpwqVBKgR4iulvtme0AB9A?view)

## Acknowledgements
Several coding conventions were used as a guide for developing this document.
* [Joint UK Land Environment Simulator (JULES) Coding Standards](http://jules-lsm.github.io/coding_standards/index.html)
* [NASA Goddard ModelE Coding Conventions](https://modelingguru.nasa.gov/servlet/JiveServlet/download/1813-5-1985/ModelE_Coding_Standards.pdf)
* [GEM-MACH Coding Standards](https://wiki.cmc.ec.gc.ca/wiki/GEM-MACH/Coding_standards)