<a id="top"></a>

# Contribute

<!-- toc -->
## Contents
  * [How to contribute](#contribute)
  * [Code Structure](#a-bit-about-code-structure)
  
<!-- endToc -->

# How to make a contribution
<a id="contribute"></a>

...

# A bit about code structure
<a id="code-structure"></a>

## Preamble

while I do believe in code formatting and structure, I do not believe it is wise to force hard code formatting at every place.
It is much more important for the programmer and code-maintainer to glance at the code and see its structure at a glance.
...

## Header files and implementations

One peculiarity with this code is, that Header-files are split up in a declaration part with the file-extension '.h' and 
a implementation part with the extension '.hh'. This is done, because for heavily templated classes the header-files need to provided 
both, definition and implementation. This makes the files quite big and if implementations are made at the place of declaration 
it becomes quite hard to read. So splitting this up allows to have a similar file split as is done for plain classes in h-files and cpp-files.  

## Line
