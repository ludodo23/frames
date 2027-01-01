extends Node


func _ready() -> void:
    var smoke := FramesSmoke.new()
    var result: String = smoke.run()
    print(result)
    if result.begins_with("FRAMES_SMOKE_OK"):
        get_tree().quit(0)
    else:
        push_error(result)
        get_tree().quit(1)
