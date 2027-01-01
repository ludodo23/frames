#pragma once

#include "godot_cpp/classes/ref_counted.hpp"
#include "godot_cpp/variant/string.hpp"

using namespace godot;

class FramesSmoke : public RefCounted {
    GDCLASS(FramesSmoke, RefCounted)

protected:
    static void _bind_methods();

public:
    String run();
};
