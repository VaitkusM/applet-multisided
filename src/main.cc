// applet-multisided — view, edit and inspect one ribbon-based multi-sided
// surface patch.  The applet is the class ms::Multisided:
//
//   multisided.hh  the class: its state, loading, evaluating, editing
//   display.cc     from an evaluation to the two scenes; picking a point
//   interface.cc   the menu bar, the sidebar with its tabs, the windows
//   commands.cc    the script commands
//   names.hh       labels, script keys, limits, the Help and About texts
//   messages.hh    the list behind the Messages window
//   recent.hh      the recent files, kept between sessions
//   controls.hh    control points, template net and control vectors as draggable scene objects
//   look.hh        colours and sizes; drawing of points and lines in colour groups
//   inspect.hh     which fields are shown as iso-lines, and at which levels
//   examine.hh     the values of the fields at one point of the patch
#include "multisided.hh"

AF_MAIN(ms::Multisided)
