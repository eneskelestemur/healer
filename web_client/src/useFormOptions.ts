import { useEffect, useState } from 'react';
import {
    BuildingBlockOption, DEFAULT_REACTION_TAGS, ServerLimits,
    getBuildingBlocks, getReactionTags, getServerLimits,
} from './api';

/** Reaction tags, building block libraries and server limits for the forms. `limits` is null unless the server enforces them. */
export function useFormOptions() {
    const [reactionTags, setReactionTags] = useState<string[]>(DEFAULT_REACTION_TAGS);
    const [bbSources, setBbSources] = useState<BuildingBlockOption[]>([
        { value: 'test', label: 'Test Set' }
    ]);
    const [limits, setLimits] = useState<ServerLimits | null>(null);

    useEffect(() => {
        getReactionTags().then(tags => {
            if (tags && tags.length > 0) setReactionTags(tags);
        }).catch(err => console.error("Failed to fetch reaction tags", err));

        getBuildingBlocks().then(bbs => {
            if (bbs && bbs.length > 0) setBbSources(bbs);
        }).catch(err => console.error("Failed to fetch building blocks", err));

        getServerLimits().then(res => {
            setLimits(res.server_mode ? res.limits : null);
        }).catch(err => console.error("Failed to fetch server limits", err));
    }, []);

    return { reactionTags, bbSources, limits };
}
