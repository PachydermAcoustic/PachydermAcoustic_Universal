// SPDX-License-Identifier: GPL-3.0-or-later
// miniaudio 0.11.26 (MIT-0), https://github.com/mackron/miniaudio/tree/0.11.26
// Keep all version- and platform-dependent structures on the native side.
#define MA_NO_NULL
#define MA_NO_ENCODING
#define MA_NO_GENERATION
#define MA_NO_FLAC
#define MA_NO_MP3
#define MA_IMPLEMENTATION
#include "miniaudio.h"

#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT __attribute__((visibility("default")))
#endif

typedef struct {
    ma_engine engine;
    ma_audio_buffer buffer;
    ma_sound sound;
    ma_bool32 hasBuffer;
} playback;

EXPORT const char* pach_error(ma_result result)
{
    return ma_result_description(result);
}

EXPORT void pach_close(playback* player)
{
    ma_sound_uninit(&player->sound);
    if (player->hasBuffer) ma_audio_buffer_uninit(&player->buffer);
    ma_engine_uninit(&player->engine);
    free(player);
}

static ma_result open_wave(playback* player, const char* path)
{
    const ma_uint32 flags = MA_SOUND_FLAG_STREAM | MA_SOUND_FLAG_NO_SPATIALIZATION | MA_SOUND_FLAG_NO_PITCH;
#ifdef _WIN32
    int length = MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, NULL, 0);
    if (length == 0) return MA_INVALID_ARGS;
    wchar_t* wide = (wchar_t*)malloc(sizeof(wchar_t) * length);
    if (wide == NULL) return MA_OUT_OF_MEMORY;
    MultiByteToWideChar(CP_UTF8, MB_ERR_INVALID_CHARS, path, -1, wide, length);
    ma_result result = ma_sound_init_from_file_w(&player->engine, wide, flags, NULL, NULL, &player->sound);
    free(wide);
    return result;
#else
    return ma_sound_init_from_file(&player->engine, path, flags, NULL, NULL, &player->sound);
#endif
}

EXPORT ma_result pach_open(playback** output, const char* path, const float* samples,
                           ma_uint32 frames, ma_uint32 channels, ma_uint32 rate)
{
    *output = NULL;
    playback* player = (playback*)calloc(1, sizeof(playback));
    if (player == NULL) return MA_OUT_OF_MEMORY;
    ma_result result = ma_engine_init(NULL, &player->engine);
    if (result != MA_SUCCESS) {
        free(player);
        return result;
    }

    if (path != NULL) {
        result = open_wave(player, path);
    } else {
        // Copy before returning to .NET. The audio thread never touches managed memory.
        ma_audio_buffer_config config = ma_audio_buffer_config_init(ma_format_f32, channels, frames, samples, NULL);
        config.sampleRate = rate;
        result = ma_audio_buffer_init_copy(&config, &player->buffer);
        if (result == MA_SUCCESS) {
            player->hasBuffer = MA_TRUE;
            result = ma_sound_init_from_data_source(&player->engine, &player->buffer,
                MA_SOUND_FLAG_NO_SPATIALIZATION | MA_SOUND_FLAG_NO_PITCH, NULL, &player->sound);
        }
    }
    if (result != MA_SUCCESS) {
        if (player->hasBuffer) ma_audio_buffer_uninit(&player->buffer);
        ma_engine_uninit(&player->engine);
        free(player);
        return result;
    }
    *output = player;
    return MA_SUCCESS;
}

EXPORT ma_result pach_start(playback* player) { return ma_sound_start(&player->sound); }
EXPORT ma_result pach_pause(playback* player) { return ma_sound_stop(&player->sound); }
EXPORT ma_bool32 pach_ended(playback* player) { return ma_sound_at_end(&player->sound); }
EXPORT void pach_volume(playback* player, float volume) { ma_sound_set_volume(&player->sound, volume); }
EXPORT void pach_loop(playback* player, ma_bool32 loop) { ma_sound_set_looping(&player->sound, loop); }
EXPORT ma_result pach_seek(playback* player, float seconds) { return ma_sound_seek_to_second(&player->sound, seconds); }
