import { Group, Text, Tooltip } from '@mantine/core';
import { IconInfoCircle } from '@tabler/icons-react';

export const LabelWithTooltip = ({ label, tooltip }: { label: string, tooltip: string }) => (
    <Group gap={5}>
        <Text size="sm" fw={500}>{label}</Text>
        <Tooltip label={tooltip} multiline w={220} withArrow>
            <IconInfoCircle size={14} style={{ cursor: 'help', color: 'var(--mantine-color-dimmed)' }} />
        </Tooltip>
    </Group>
);
