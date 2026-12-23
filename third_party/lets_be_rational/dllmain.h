//
// Minimal shim for the DLL_EXPORT macro used throughout Jäckel's
// "Let's Be Rational" sources (lets_be_rational.h, normaldistribution.h).
//
// The original dllmain.h from LetsBeRational.7z is a Windows DLL entry point
// that defines DLL_EXPORT as __declspec(dllexport/dllimport). On macOS/Linux
// we link this code statically into the pybind module, so no symbol export
// decoration is needed — DLL_EXPORT expands to nothing.
//
#ifndef DLLMAIN_H
#define DLLMAIN_H

#define DLL_EXPORT

#endif // DLLMAIN_H
