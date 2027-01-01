<img src="assets/wordmark.png" alt="Frames">

Reference frame tree management as one header only.

Depends on [interpolation](https://github.com/ludodo23/interpolation).

# Install

Just copy both header files in your project:

```cpp
#include "interpolation.hpp"
#define FRAMES_WITH_EIGEN  // optional, enables the built-in Eigen backend
#include "frames.hpp"
```

# Godot smoke test

An optional Godot 4 GDExtension smoke test is available in [tests/godot](tests/godot/README.md).

# License
This project is licensed under the CeCILL-C license.

See:
* LICENSE.fr (version française officielle) or https://cecill.info/licences/Licence_CeCILL-C_V1-fr.html for online version.
* LICENSE.en (official English translation) or https://cecill.info/licences/Licence_CeCILL-C_V1-en.html for online version.

# Documentation

Full documentation is available [here](https://ludodo23.github.io/frames/)
