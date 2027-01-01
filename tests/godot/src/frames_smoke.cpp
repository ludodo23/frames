#include "frames_smoke.h"

#include "frames.hpp"
#include "godot_cpp/core/class_db.hpp"
#include "godot_cpp/variant/variant.hpp"

namespace {
struct SmokeTranslation {
    frames::Vector3 operator()(double, const frames::EigenFrameGraph &) const {
        return frames::Vector3(1.0, 2.0, 3.0);
    }
};
}

void FramesSmoke::_bind_methods() {
    godot::ClassDB::bind_method(D_METHOD("run"), &FramesSmoke::run);
}

String FramesSmoke::run() {
    frames::EigenFrameGraph graph;
    SmokeTranslation translation;
    const frames::Vector3 expected(1.0, 2.0, 3.0);
    const int frame = graph.add_frame(
        0,
        frames::ConstantRotation{frames::EigenBackend::quat_identity()},
        translation);
    graph.update(0.0);
    const frames::Vector3 position = graph.position(frame, 0);

    frames::EigenFrameGraph copy(graph);
    copy.remove_frame(frame);
    const bool independent = graph.is_alive(frame) && !copy.is_alive(frame) &&
        !graph.get_children(0).empty() && copy.get_children(0).empty();

    if ((position - expected).norm() > 1e-9 || !independent) {
        return vformat(
            "FRAMES_SMOKE_FAIL position=(%f, %f, %f) graph_alive=%d copy_alive=%d",
            position.x(), position.y(), position.z(), graph.is_alive(frame), copy.is_alive(frame));
    }

    return vformat(
        "FRAMES_SMOKE_OK version=%s position=(%f, %f, %f) copy=independent",
        String(FRAMES_VERSION), position.x(), position.y(), position.z());
}
